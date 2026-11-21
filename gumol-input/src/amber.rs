// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Amber `prmtop` / `inpcrd` reader.
//!
//! The reader consumes a topology `tleap` has already expanded. It does not
//! reapply wildcard dihedral rules, and it does not ship Amber parameter files.
//! Bond and angle force constants in a prmtop multiply \((\Delta x)^2\) with no
//! factor of one half. Gumol's harmonic potential includes that factor, so
//! those constants are doubled on import. Dihedral constants are not doubled:
//! both codes use \(k(1+\cos(n\phi-\delta))\). Charges are divided by 18.2223
//! to recover elementary charges. Lennard-Jones coefficients stay in the
//! \(A/r^{12}-B/r^{6}\) form.

use std::collections::{BTreeMap, HashMap};

use gumol_core::units;
use gumol_core::{
    Dihedral, Ewald, Harmonic, LennardJonesAB, Molecule, PairInteraction, PairRestriction,
    Particle, SharedEwald, System, Torsion, TorsionSum, UnitCell,
};
use log::warn;

use crate::Error;

/// Amber charge conversion. A prmtop charge is this factor times the
/// elementary charge.
const AMBER_CHARGE_TO_ELECTRON: f64 = 18.2223;
/// Restart velocities are Å per Amber time unit, and that time unit is
/// `1/20.455` ps. Gumol velocities are Å/fs.
const AMBER_VELOCITY_TO_ANGSTROM_PER_FS: f64 = 20.455 / 1000.0;

/// Coulomb solver used for a topology that carries charges.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AmberCoulomb {
    /// Classical Ewald summation.
    Ewald,
    /// Smooth particle-mesh Ewald. Available when the `pme` feature is enabled.
    #[cfg(feature = "pme")]
    Pme,
}

/// Options for [`read_amber`].
#[derive(Clone, Debug)]
pub struct AmberOptions {
    /// Real-space cutoff in Å. Required when the topology has charges or
    /// Lennard-Jones coefficients.
    pub cutoff: Option<f64>,
    /// Coulomb solver. Ignored when every charge is zero.
    pub coulomb: AmberCoulomb,
    /// Relative accuracy passed to [`Ewald::with_accuracy`].
    pub ewald_accuracy: f64,
    /// Target PME grid spacing in Å. Ignored for classical Ewald.
    pub pme_spacing: f64,
}

impl Default for AmberOptions {
    fn default() -> AmberOptions {
        AmberOptions {
            cutoff: None,
            coulomb: AmberCoulomb::Ewald,
            ewald_accuracy: 1.0e-5,
            pme_spacing: 1.0,
        }
    }
}

/// Explicit nonbonded choices in addition to the legacy Amber import options.
#[derive(Clone, Debug)]
pub struct AmberNonbondedOptions {
    /// Even PME interpolation order between 2 and 8 (default 4).
    pub pme_order: usize,
    /// Enable the existing homogeneous dispersion correction (default false).
    pub dispersion_correction: bool,
    /// Subtract each LJ type-pair energy at its cutoff, leaving forces unchanged.
    /// This changes the sampled potential and defaults to false. The initial
    /// implementation does not combine this option with dispersion correction.
    pub lj_energy_shift: bool,
}

impl Default for AmberNonbondedOptions {
    fn default() -> Self {
        Self {
            pme_order: 4,
            dispersion_correction: false,
            lj_energy_shift: false,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FieldKind {
    Integer,
    Float,
    Text,
}

struct FieldFormat {
    count: usize,
    kind: FieldKind,
    width: usize,
}

struct Flag {
    format: Option<FieldFormat>,
    lines: Vec<String>,
}

struct Inpcrd {
    coordinates: Vec<[f64; 3]>,
    velocities: Vec<[f64; 3]>,
    /// Box lengths in Å and angles in degrees, when the restart has a box.
    cell: Option<[f64; 6]>,
}

struct DihedralTerm {
    atoms: (usize, usize, usize, usize),
    improper: bool,
    include_14: bool,
    torsion: Torsion,
    scee: f64,
    scnb: f64,
}

/// Read an Amber topology and coordinates into a [`System`].
///
/// `prmtop` and `inpcrd` are the file contents, not paths. Atom indexes in
/// the resulting system match the prmtop order. Each bonded component becomes
/// its own molecule when those components occupy contiguous index ranges.
/// Otherwise every atom is placed in one molecule so the indexes stay put.
pub fn read_amber(prmtop: &str, inpcrd: &str, options: &AmberOptions) -> Result<System, Error> {
    read_amber_with_dispersion(prmtop, inpcrd, options, false)
}

/// Read an Amber system with an explicit PME interpolation order.
///
/// This requires [`AmberCoulomb::Pme`] and an even order between 2 and 8.
/// The order is a numerical setting, not an accuracy guarantee; validate the
/// resulting mesh against the system and observables being studied.
#[cfg(feature = "pme")]
pub fn read_amber_with_pme_order(
    prmtop: &str,
    inpcrd: &str,
    options: &AmberOptions,
    order: usize,
) -> Result<System, Error> {
    if options.coulomb != AmberCoulomb::Pme {
        return Err(Error::from("an explicit Amber PME order requires the PME Coulomb solver"));
    }
    read_amber_with_dispersion_and_pme_order(prmtop, inpcrd, options, false, order)
}

/// Reject non-finite numeric input in the restricted recovery reconstruction path.
pub(crate) fn validate_recovery_amber_finite(prmtop: &str, inpcrd: &str) -> Result<(), Error> {
    let flags = parse_flags(prmtop)?;
    for (name, flag) in &flags {
        if flag.format.as_ref().is_some_and(|format| format.kind == FieldKind::Float)
            && flag_floats(&flags, name)?.iter().any(|value| !value.is_finite())
        {
            return Err(Error::from(format!("Amber {name} contains non-finite values")));
        }
    }
    let coordinates = read_inpcrd(inpcrd)?;
    if coordinates
        .coordinates
        .iter()
        .flatten()
        .chain(coordinates.velocities.iter().flatten())
        .chain(coordinates.cell.iter().flatten())
        .any(|value| !value.is_finite())
    {
        return Err(Error::from("Amber coordinates, velocities and cell must be finite"));
    }
    Ok(())
}

pub(crate) fn read_amber_with_dispersion(
    prmtop: &str,
    inpcrd: &str,
    options: &AmberOptions,
    dispersion_correction: bool,
) -> Result<System, Error> {
    read_amber_with_dispersion_and_pme_order(prmtop, inpcrd, options, dispersion_correction, 4)
}

fn validate_amber_options(options: &AmberOptions, pme_order: usize) -> Result<(), Error> {
    if !(2..=8).contains(&pme_order) || !pme_order.is_multiple_of(2) {
        return Err(Error::from("Amber PME order must be an even integer from 2 to 8"));
    }
    if options.ewald_accuracy <= 0.0 {
        return Err(Error::from("Amber Ewald accuracy must be positive"));
    }
    if !options.pme_spacing.is_finite() || options.pme_spacing <= 0.0 {
        return Err(Error::from("Amber PME spacing must be finite and positive"));
    }
    Ok(())
}

pub(crate) fn read_amber_with_dispersion_and_pme_order(
    prmtop: &str,
    inpcrd: &str,
    options: &AmberOptions,
    dispersion_correction: bool,
    pme_order: usize,
) -> Result<System, Error> {
    read_amber_with_nonbonded_options(
        prmtop,
        inpcrd,
        options,
        &AmberNonbondedOptions {
            pme_order,
            dispersion_correction,
            lj_energy_shift: false,
        },
    )
}

/// Import Amber with explicitly selected LJ energy shifting and mesh settings.
/// The legacy entry points retain their original unshifted-energy behavior.
pub fn read_amber_with_nonbonded_options(
    prmtop: &str,
    inpcrd: &str,
    options: &AmberOptions,
    nonbonded: &AmberNonbondedOptions,
) -> Result<System, Error> {
    if nonbonded.lj_energy_shift && nonbonded.dispersion_correction {
        return Err(Error::from("Amber LJ energy shifting with dispersion correction is not supported; specify the intended potential explicitly"));
    }
    validate_amber_options(options, nonbonded.pme_order)?;
    let flags = parse_flags(prmtop)?;
    let natom = flag_floats(&flags, "CHARGE")?.len();
    if natom == 0 {
        return Err(Error::from("Amber topology contains no atoms"));
    }
    let coordinates = read_inpcrd(inpcrd)?;
    if coordinates.coordinates.len() != natom {
        return Err(Error::from(format!(
            "inpcrd has {} atoms but the prmtop has {natom}",
            coordinates.coordinates.len()
        )));
    }

    let charges = flag_floats(&flags, "CHARGE")?;
    let masses = flag_floats(&flags, "MASS")?;
    let type_index = flag_integers(&flags, "ATOM_TYPE_INDEX")?;
    if charges.len() != natom || masses.len() != natom || type_index.len() != natom {
        return Err(Error::from(
            "CHARGE, MASS, and ATOM_TYPE_INDEX must each contain one entry per atom",
        ));
    }
    let ntypes = type_index.iter().copied().max().unwrap_or(0);
    if ntypes <= 0 {
        return Err(Error::from("ATOM_TYPE_INDEX must be positive"));
    }
    let ntypes = ntypes as usize;
    let type_names = atom_type_names(&flags, ntypes)?;

    let lj_index = flag_integers(&flags, "NONBONDED_PARM_INDEX")?;
    let acoef = flag_floats(&flags, "LENNARD_JONES_ACOEF")?;
    let bcoef = flag_floats(&flags, "LENNARD_JONES_BCOEF")?;
    if lj_index.len() != ntypes * ntypes {
        return Err(Error::from(format!(
            "NONBONDED_PARM_INDEX has {} entries; expected {} for {ntypes} types",
            lj_index.len(),
            ntypes * ntypes
        )));
    }
    if acoef.len() != bcoef.len() {
        return Err(Error::from("LENNARD_JONES_ACOEF and LENNARD_JONES_BCOEF differ in length"));
    }

    let bonds = read_bonds(&flags)?;
    let angles = read_angles(&flags)?;
    let dihedrals = read_dihedrals(&flags)?;
    let (lj_scales, coulomb_scales) = pair_scales(natom, &flags, &dihedrals)?;

    let has_lj = acoef.iter().zip(bcoef.iter()).any(|(&a, &b)| a != 0.0 || b != 0.0);
    let has_charge = charges.iter().any(|charge| *charge != 0.0);
    if (has_lj || has_charge) && options.cutoff.is_none() {
        return Err(Error::from(
            "amber_cutoff is required when the topology has charges or Lennard-Jones coefficients",
        ));
    }
    if let Some(cutoff) = options.cutoff {
        if cutoff <= 0.0 {
            return Err(Error::from("amber_cutoff must be positive"));
        }
    }

    let mut system = System::with_cell(cell_from_inpcrd(coordinates.cell)?);
    if nonbonded.dispersion_correction && system.cell.is_infinite() {
        return Err(Error::from("Amber dispersion correction requires a periodic cell"));
    }
    add_molecules(
        &mut system,
        natom,
        &bonds,
        &AmberAtoms {
            type_index: &type_index,
            type_names: &type_names,
            charges: &charges,
            masses: &masses,
            inpcrd: &coordinates,
        },
    )?;
    add_bonded_potentials(&mut system, &bonds, &angles, &dihedrals);
    if has_lj {
        let cutoff = options.cutoff.expect("cutoff checked above");
        add_lennard_jones(&mut system, &type_names, &lj_index, &acoef, &bcoef, cutoff, nonbonded)?;
        for (&(i, j), &scale) in &lj_scales {
            system.set_lennard_jones_scale(i, j, scale);
        }
    }
    if has_charge {
        let cutoff = options.cutoff.expect("cutoff checked above");
        add_coulomb(&mut system, options, cutoff, coulomb_scales, nonbonded.pme_order);
    }
    warn_missing_bonded(&system);
    attach_labels(&mut system, &flags, natom)?;
    Ok(system)
}

fn attach_labels(
    system: &mut System,
    flags: &BTreeMap<String, Flag>,
    natom: usize,
) -> Result<(), Error> {
    let names = optional_text(flags, "ATOM_NAME")?;
    let residues = optional_text(flags, "RESIDUE_LABEL")?;
    let pointers = optional_integers(flags, "RESIDUE_POINTER")?;
    let numbers = optional_integers(flags, "ATOMIC_NUMBER")?;
    if names.is_none() && residues.is_none() && pointers.is_none() && numbers.is_none() {
        return Ok(());
    }
    if residues.is_some() != pointers.is_some() {
        return Err(Error::from("RESIDUE_LABEL and RESIDUE_POINTER must both be present"));
    }
    let mut labels = vec![gumol_core::AtomLabel::unknown(); natom];
    if let Some(names) = names {
        if names.len() != natom {
            return Err(Error::from("ATOM_NAME must contain one entry per atom"));
        }
        for (label, name) in labels.iter_mut().zip(names) {
            label.atom = name;
        }
    }
    if let (Some(residues), Some(pointers)) = (residues, pointers) {
        assign_residues(&mut labels, &residues, &pointers, natom)?;
    }
    if let Some(numbers) = numbers {
        if numbers.len() != natom {
            return Err(Error::from("ATOMIC_NUMBER must contain one entry per atom"));
        }
        for (label, number) in labels.iter_mut().zip(numbers) {
            if !(0..=255).contains(&number) {
                return Err(Error::from(format!("ATOMIC_NUMBER {number} is outside 0..=255")));
            }
            label.atomic_number = number as u8;
        }
    }
    system.set_atom_labels(labels);
    Ok(())
}

fn assign_residues(
    labels: &mut [gumol_core::AtomLabel],
    residues: &[String],
    pointers: &[i64],
    natom: usize,
) -> Result<(), Error> {
    if residues.len() != pointers.len() || residues.is_empty() {
        return Err(Error::from(
            "RESIDUE_LABEL and RESIDUE_POINTER must describe the same residues",
        ));
    }
    let mut starts = Vec::with_capacity(pointers.len());
    for (index, pointer) in pointers.iter().enumerate() {
        if *pointer <= 0 {
            return Err(Error::from("RESIDUE_POINTER entries are 1-based atom indexes"));
        }
        let start = (*pointer as usize) - 1;
        if start >= natom {
            return Err(Error::from("RESIDUE_POINTER points past the last atom"));
        }
        if index > 0 && start <= starts[index - 1] {
            return Err(Error::from("RESIDUE_POINTER must increase"));
        }
        starts.push(start);
    }
    if starts[0] != 0 {
        return Err(Error::from("the first RESIDUE_POINTER must be 1"));
    }
    for (residue, &start) in starts.iter().enumerate() {
        let end = starts.get(residue + 1).copied().unwrap_or(natom);
        for label in &mut labels[start..end] {
            label.residue.clone_from(&residues[residue]);
            label.residue_number = residue + 1;
        }
    }
    Ok(())
}

fn cell_from_inpcrd(box_values: Option<[f64; 6]>) -> Result<UnitCell, Error> {
    let Some([a, b, c, alpha, beta, gamma]) = box_values else {
        return Ok(UnitCell::infinite());
    };
    if a == 0.0 && b == 0.0 && c == 0.0 {
        return Ok(UnitCell::infinite());
    }
    if a <= 0.0 || b <= 0.0 || c <= 0.0 {
        return Err(Error::from("inpcrd box lengths must be positive"));
    }
    let right = |angle: f64| (angle - 90.0).abs() < 1.0e-3;
    if right(alpha) && right(beta) && right(gamma) {
        Ok(UnitCell::ortho(a, b, c))
    } else {
        Ok(UnitCell::triclinic(a, b, c, alpha, beta, gamma))
    }
}

struct AmberAtoms<'a> {
    type_index: &'a [i64],
    type_names: &'a [String],
    charges: &'a [f64],
    masses: &'a [f64],
    inpcrd: &'a Inpcrd,
}

fn add_molecules(
    system: &mut System,
    natom: usize,
    bonds: &[(usize, usize, Harmonic)],
    topology: &AmberAtoms<'_>,
) -> Result<(), Error> {
    let pairs: Vec<(usize, usize)> = bonds.iter().map(|(i, j, _)| (*i, *j)).collect();
    if pairs.iter().any(|&(i, j)| i == j || i >= natom || j >= natom) {
        return Err(Error::from("invalid Amber bond endpoints"));
    }
    let groups = contiguous_groups(natom, &pairs);
    let mut owner = vec![0; natom];
    for (id, group) in groups.iter().enumerate() {
        for &atom in group {
            owner[atom] = id;
        }
    }
    let mut local_bonds = vec![Vec::new(); groups.len()];
    for (i, j) in pairs {
        let id = owner[i];
        let origin = groups[id][0];
        local_bonds[id].push((i - origin, j - origin));
    }
    for (group, bonds) in groups.into_iter().zip(local_bonds) {
        let mut atoms = Vec::with_capacity(group.len());
        for &index in &group {
            let type_id = topology.type_index[index];
            if type_id <= 0 || type_id as usize > topology.type_names.len() {
                return Err(Error::from(format!("atom {index} has atom type {type_id}")));
            }
            let mut particle = Particle::with_position(
                topology.type_names[(type_id as usize) - 1].clone(),
                gumol_core::Vector3D::new(
                    topology.inpcrd.coordinates[index][0],
                    topology.inpcrd.coordinates[index][1],
                    topology.inpcrd.coordinates[index][2],
                ),
            );
            particle.mass = topology.masses[index];
            particle.charge = topology.charges[index] / AMBER_CHARGE_TO_ELECTRON;
            if let Some(velocity) = topology.inpcrd.velocities.get(index) {
                let scale = AMBER_VELOCITY_TO_ANGSTROM_PER_FS;
                particle.velocity = gumol_core::Vector3D::new(
                    velocity[0] * scale,
                    velocity[1] * scale,
                    velocity[2] * scale,
                );
            }
            atoms.push(particle);
        }
        system.add_molecule(Molecule::from_particles_and_bonds(atoms, bonds));
    }
    Ok(())
}

fn union_find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

fn union_unite(parent: &mut [usize], a: usize, b: usize) {
    let a = union_find(parent, a);
    let b = union_find(parent, b);
    if a != b {
        parent[b] = a;
    }
}

fn contiguous_groups(natom: usize, bonds: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..natom).collect();
    for &(i, j) in bonds {
        if i < natom && j < natom {
            union_unite(&mut parent, i, j);
        }
    }
    let mut grouped: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for atom in 0..natom {
        grouped.entry(union_find(&mut parent, atom)).or_default().push(atom);
    }
    let mut groups: Vec<Vec<usize>> = grouped.into_values().collect();
    for group in &mut groups {
        group.sort_unstable();
    }
    groups.sort_by_key(|group| group[0]);

    let contiguous = groups.iter().try_fold(0usize, |expected, group| {
        if group.first().copied() == Some(expected)
            && group.last().copied() == Some(expected + group.len() - 1)
        {
            Some(expected + group.len())
        } else {
            None
        }
    }) == Some(natom);
    if contiguous {
        groups
    } else {
        vec![(0..natom).collect()]
    }
}

fn add_bonded_potentials(
    system: &mut System,
    bonds: &[(usize, usize, Harmonic)],
    angles: &[(usize, usize, usize, Harmonic)],
    dihedrals: &[DihedralTerm],
) {
    for &(i, j, potential) in bonds {
        system.set_indexed_bond_potential(i, j, Box::new(potential));
    }
    for &(i, j, k, potential) in angles {
        system.set_indexed_angle_potential(i, j, k, Box::new(potential));
    }

    let mut proper: BTreeMap<(usize, usize, usize, usize), Vec<Torsion>> = BTreeMap::new();
    let mut improper: BTreeMap<(usize, usize, usize, usize), Vec<Torsion>> = BTreeMap::new();
    for term in dihedrals {
        let canonical = Dihedral::new(term.atoms.0, term.atoms.1, term.atoms.2, term.atoms.3);
        let key = (canonical.i(), canonical.j(), canonical.k(), canonical.m());
        // Gumol's dihedral is unchanged when the four atoms are reversed, so
        // the prmtop phase is stored as written.
        let torsion = term.torsion;
        if term.improper {
            improper.entry(key).or_default().push(torsion);
        } else {
            proper.entry(key).or_default().push(torsion);
        }
    }
    for (key, terms) in proper {
        system.set_indexed_dihedral_potential(
            key.0,
            key.1,
            key.2,
            key.3,
            Box::new(TorsionSum::new(terms)),
        );
    }
    for (key, terms) in improper {
        system.add_improper_dihedral(key.0, key.1, key.2, key.3, Box::new(TorsionSum::new(terms)));
    }
}

fn add_lennard_jones(
    system: &mut System,
    type_names: &[String],
    lj_index: &[i64],
    acoef: &[f64],
    bcoef: &[f64],
    cutoff: f64,
    nonbonded: &AmberNonbondedOptions,
) -> Result<(), Error> {
    let ntypes = type_names.len();
    for type_i in 0..ntypes {
        for type_j in type_i..ntypes {
            let index = lj_parameter_index(lj_index, ntypes, type_i, type_j)?;
            if index >= acoef.len() {
                return Err(Error::from(format!(
                    "Lennard-Jones parameter index {} is outside the coefficient arrays",
                    index + 1
                )));
            }
            let a = units::from(acoef[index], "kcal/mol")?;
            let b = units::from(bcoef[index], "kcal/mol")?;
            if a == 0.0 && b == 0.0 {
                continue;
            }
            let potential = Box::new(LennardJonesAB { a, b });
            let mut interaction = if nonbonded.lj_energy_shift {
                PairInteraction::shifted(potential, cutoff)
            } else {
                PairInteraction::new(potential, cutoff)
            };
            interaction.set_restriction(PairRestriction::Exclude13);
            if nonbonded.dispersion_correction {
                interaction.enable_tail_corrections();
            }
            system.set_pair_potential((&type_names[type_i], &type_names[type_j]), interaction);
        }
    }
    Ok(())
}

fn lj_parameter_index(
    index: &[i64],
    ntypes: usize,
    type_i: usize,
    type_j: usize,
) -> Result<usize, Error> {
    let pointer = index[type_i * ntypes + type_j];
    if pointer <= 0 {
        return Err(Error::from(format!(
            "NONBONDED_PARM_INDEX for types {} and {} is {pointer}",
            type_i + 1,
            type_j + 1
        )));
    }
    Ok((pointer as usize) - 1)
}

fn add_coulomb(
    system: &mut System,
    options: &AmberOptions,
    cutoff: f64,
    scales: HashMap<(usize, usize), f64>,
    pme_order: usize,
) {
    #[cfg(not(feature = "pme"))]
    let _ = pme_order;
    match options.coulomb {
        AmberCoulomb::Ewald => {
            let mut ewald = Ewald::with_accuracy(cutoff, options.ewald_accuracy, system);
            ewald.set_restriction(PairRestriction::Exclude13);
            ewald.set_coulomb_pair_scales(scales);
            system.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));
        }
        #[cfg(feature = "pme")]
        AmberCoulomb::Pme => {
            let ewald = Ewald::with_accuracy(cutoff, options.ewald_accuracy, system);
            let mut pme =
                gumol_core::Pme::new(cutoff, options.pme_spacing, pme_order, Some(ewald.alpha));
            pme.set_restriction(PairRestriction::Exclude13);
            pme.set_coulomb_pair_scales(scales);
            system.set_coulomb_potential(Box::new(gumol_core::SharedPme::new(pme)));
        }
    }
}

fn warn_missing_bonded(system: &System) {
    let mut missing_bonds = 0usize;
    let mut missing_angles = 0usize;
    let mut missing_dihedrals = 0usize;
    for molecule in system.molecules() {
        for bond in molecule.bonds() {
            if system.bond_potential(bond.i(), bond.j()).is_none() {
                missing_bonds += 1;
            }
        }
        for angle in molecule.angles() {
            if system.angle_potential(angle.i(), angle.j(), angle.k()).is_none() {
                missing_angles += 1;
            }
        }
        for dihedral in molecule.dihedrals() {
            if system
                .dihedral_potential(dihedral.i(), dihedral.j(), dihedral.k(), dihedral.m())
                .is_none()
            {
                missing_dihedrals += 1;
            }
        }
    }
    if missing_bonds > 0 {
        warn!("{missing_bonds} bonds have no prmtop parameters");
    }
    if missing_angles > 0 {
        warn!("{missing_angles} angles have no prmtop parameters");
    }
    if missing_dihedrals > 0 {
        warn!("{missing_dihedrals} proper dihedrals have no prmtop parameters");
    }
}

type ScaleMap = HashMap<(usize, usize), f64>;

fn pair_scales(
    natom: usize,
    flags: &BTreeMap<String, Flag>,
    dihedrals: &[DihedralTerm],
) -> Result<(ScaleMap, ScaleMap), Error> {
    let mut lennard_jones = HashMap::new();
    let mut coulomb = HashMap::new();
    if let (Some(counts), Some(list)) = (
        optional_integers(flags, "NUMBER_EXCLUDED_ATOMS")?,
        optional_integers(flags, "EXCLUDED_ATOMS_LIST")?,
    ) {
        if counts.len() != natom {
            return Err(Error::from("NUMBER_EXCLUDED_ATOMS must contain one entry per atom"));
        }
        let mut cursor = 0usize;
        for atom in 0..natom {
            let count = counts[atom];
            if count < 0 {
                return Err(Error::from("NUMBER_EXCLUDED_ATOMS contains a negative count"));
            }
            for _ in 0..count {
                if cursor >= list.len() {
                    return Err(Error::from(
                        "EXCLUDED_ATOMS_LIST is shorter than NUMBER_EXCLUDED_ATOMS",
                    ));
                }
                let other = list[cursor];
                cursor += 1;
                if other <= 0 {
                    continue;
                }
                let other = (other as usize) - 1;
                if other >= natom || other == atom {
                    return Err(Error::from(format!("excluded atom index {other} is invalid")));
                }
                let key = ordered_pair(atom, other);
                let _ = lennard_jones.insert(key, 0.0);
                let _ = coulomb.insert(key, 0.0);
            }
        }
    }

    for term in dihedrals {
        if term.improper || !term.include_14 {
            continue;
        }
        let key = ordered_pair(term.atoms.0, term.atoms.3);
        let coulomb_scale = if term.scee == 0.0 {
            0.0
        } else {
            1.0 / term.scee
        };
        let lennard_jones_scale = if term.scnb == 0.0 {
            0.0
        } else {
            1.0 / term.scnb
        };
        if let Some(previous) = coulomb.get(&key) {
            if *previous != 0.0 && (*previous - coulomb_scale).abs() > 1.0e-8 {
                warn!(
                    "replacing Coulomb 1-4 scale of atoms {}-{} ({previous} -> {coulomb_scale})",
                    term.atoms.0, term.atoms.3
                );
            }
        }
        let _ = coulomb.insert(key, coulomb_scale);
        let _ = lennard_jones.insert(key, lennard_jones_scale);
    }
    Ok((lennard_jones, coulomb))
}

fn ordered_pair(i: usize, j: usize) -> (usize, usize) {
    if i < j {
        (i, j)
    } else {
        (j, i)
    }
}

fn read_bonds(flags: &BTreeMap<String, Flag>) -> Result<Vec<(usize, usize, Harmonic)>, Error> {
    let mut bonds = Vec::new();
    let constants = optional_floats(flags, "BOND_FORCE_CONSTANT")?.unwrap_or_default();
    let equilibria = optional_floats(flags, "BOND_EQUIL_VALUE")?.unwrap_or_default();
    if constants.len() != equilibria.len() {
        return Err(Error::from("BOND_FORCE_CONSTANT and BOND_EQUIL_VALUE differ in length"));
    }
    for name in ["BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"] {
        let Some(entries) = optional_integers(flags, name)? else {
            continue;
        };
        if entries.len() % 3 != 0 {
            return Err(Error::from(format!("{name} must contain 3 integers per bond")));
        }
        for chunk in entries.chunks(3) {
            let parameter = parameter_index(chunk[2], name)?;
            if parameter >= constants.len() {
                return Err(Error::from(format!(
                    "{name} parameter index {} is out of range",
                    chunk[2]
                )));
            }
            bonds.push((
                atom_pointer(chunk[0])?,
                atom_pointer(chunk[1])?,
                Harmonic {
                    k: units::from(2.0 * constants[parameter], "kcal/mol/A^2")?,
                    x0: equilibria[parameter],
                },
            ));
        }
    }
    Ok(bonds)
}

fn read_angles(
    flags: &BTreeMap<String, Flag>,
) -> Result<Vec<(usize, usize, usize, Harmonic)>, Error> {
    let mut angles = Vec::new();
    let constants = optional_floats(flags, "ANGLE_FORCE_CONSTANT")?.unwrap_or_default();
    let equilibria = optional_floats(flags, "ANGLE_EQUIL_VALUE")?.unwrap_or_default();
    if constants.len() != equilibria.len() {
        return Err(Error::from("ANGLE_FORCE_CONSTANT and ANGLE_EQUIL_VALUE differ in length"));
    }
    for name in ["ANGLES_INC_HYDROGEN", "ANGLES_WITHOUT_HYDROGEN"] {
        let Some(entries) = optional_integers(flags, name)? else {
            continue;
        };
        if entries.len() % 4 != 0 {
            return Err(Error::from(format!("{name} must contain 4 integers per angle")));
        }
        for chunk in entries.chunks(4) {
            let parameter = parameter_index(chunk[3], name)?;
            if parameter >= constants.len() {
                return Err(Error::from(format!(
                    "{name} parameter index {} is out of range",
                    chunk[3]
                )));
            }
            angles.push((
                atom_pointer(chunk[0])?,
                atom_pointer(chunk[1])?,
                atom_pointer(chunk[2])?,
                Harmonic {
                    k: units::from(2.0 * constants[parameter], "kcal/mol/rad^2")?,
                    x0: equilibria[parameter],
                },
            ));
        }
    }
    Ok(angles)
}

fn read_dihedrals(flags: &BTreeMap<String, Flag>) -> Result<Vec<DihedralTerm>, Error> {
    let constants = optional_floats(flags, "DIHEDRAL_FORCE_CONSTANT")?.unwrap_or_default();
    let periodicities = optional_floats(flags, "DIHEDRAL_PERIODICITY")?.unwrap_or_default();
    let phases = optional_floats(flags, "DIHEDRAL_PHASE")?.unwrap_or_default();
    if constants.len() != periodicities.len() || constants.len() != phases.len() {
        return Err(Error::from(
            "DIHEDRAL_FORCE_CONSTANT, DIHEDRAL_PERIODICITY, and DIHEDRAL_PHASE differ in length",
        ));
    }
    // AMBER stores these alongside the torsion parameters (NPTRA), and
    // each dihedral's fifth integer selects the corresponding parameter.
    let scee = optional_floats(flags, "SCEE_SCALE_FACTOR")?.unwrap_or_default();
    let scnb = optional_floats(flags, "SCNB_SCALE_FACTOR")?.unwrap_or_default();
    if scee.is_empty() != scnb.is_empty() {
        return Err(Error::from(
            "SCEE_SCALE_FACTOR and SCNB_SCALE_FACTOR must both be present or both be absent",
        ));
    }
    if !scee.is_empty() && scee.len() != constants.len() {
        return Err(Error::from(format!(
            "SCEE_SCALE_FACTOR has {} entries for {} dihedral parameters",
            scee.len(),
            constants.len()
        )));
    }
    if !scnb.is_empty() && scnb.len() != constants.len() {
        return Err(Error::from(format!(
            "SCNB_SCALE_FACTOR has {} entries for {} dihedral parameters",
            scnb.len(),
            constants.len()
        )));
    }
    if scee.iter().chain(&scnb).any(|scale| *scale < 0.0) {
        return Err(Error::from("SCEE_SCALE_FACTOR and SCNB_SCALE_FACTOR must be non-negative"));
    }
    let mut raw = Vec::new();
    for name in ["DIHEDRALS_INC_HYDROGEN", "DIHEDRALS_WITHOUT_HYDROGEN"] {
        let Some(entries) = optional_integers(flags, name)? else {
            continue;
        };
        if entries.len() % 5 != 0 {
            return Err(Error::from(format!("{name} must contain 5 integers per dihedral")));
        }
        for chunk in entries.chunks(5) {
            let parameter = parameter_index(chunk[4], name)?;
            if parameter >= constants.len() {
                return Err(Error::from(format!(
                    "{name} parameter index {} is out of range",
                    chunk[4]
                )));
            }
            let periodicity = periodicities[parameter];
            let n = periodicity.abs().round();
            if (periodicity.abs() - n).abs() > 1.0e-4 || n > f64::from(u32::MAX) {
                return Err(Error::from(format!(
                    "dihedral periodicity {periodicity} is not an integer multiplicity"
                )));
            }
            raw.push(DihedralTerm {
                atoms: (
                    atom_pointer(chunk[0])?,
                    atom_pointer(chunk[1])?,
                    atom_pointer(chunk[2])?,
                    atom_pointer(chunk[3])?,
                ),
                improper: chunk[3] < 0,
                include_14: chunk[2] >= 0,
                torsion: Torsion {
                    k: units::from(constants[parameter], "kcal/mol")?,
                    n: n as usize,
                    delta: phases[parameter],
                },
                scee: scee.get(parameter).copied().unwrap_or(1.2),
                scnb: scnb.get(parameter).copied().unwrap_or(2.0),
            });
        }
    }
    Ok(raw)
}

/// Atom pointers in a prmtop are `3 * index`. The sign is a separate flag, so
/// atom 0 is stored as pointer 0. A negative index cannot name atom 0.
fn atom_pointer(pointer: i64) -> Result<usize, Error> {
    let magnitude = pointer.unsigned_abs();
    if !magnitude.is_multiple_of(3) {
        return Err(Error::from(format!("Amber atom pointer {pointer} is not a multiple of 3")));
    }
    Ok((magnitude / 3) as usize)
}

fn parameter_index(value: i64, section: &str) -> Result<usize, Error> {
    if value < 1 {
        return Err(Error::from(format!("{section} has a parameter index of {value}")));
    }
    Ok((value as usize) - 1)
}

fn atom_type_names(flags: &BTreeMap<String, Flag>, ntypes: usize) -> Result<Vec<String>, Error> {
    let mut names = vec![String::new(); ntypes];
    if flags.contains_key("AMBER_ATOM_TYPE") {
        let labels = flag_text(flags, "AMBER_ATOM_TYPE")?;
        // One label per atom, not per type. The type name is taken from the
        // first atom that uses each type index when a per-type list is absent.
        let type_index = flag_integers(flags, "ATOM_TYPE_INDEX")?;
        if labels.len() != type_index.len() {
            return Err(Error::from("AMBER_ATOM_TYPE must contain one entry per atom"));
        }
        for (label, type_id) in labels.iter().zip(type_index.iter()) {
            let slot = (*type_id as usize).checked_sub(1).ok_or_else(|| {
                Error::from(format!("ATOM_TYPE_INDEX value {type_id} is not positive"))
            })?;
            if slot >= ntypes {
                return Err(Error::from(format!(
                    "ATOM_TYPE_INDEX value {type_id} exceeds the type count"
                )));
            }
            let label = label.trim();
            if names[slot].is_empty() && !label.is_empty() {
                names[slot] = label.to_string();
            }
        }
    }
    let mut seen = BTreeMap::<String, usize>::new();
    for (index, name) in names.iter_mut().enumerate() {
        if name.is_empty() {
            *name = format!("AT{}", index + 1);
        }
        if let Some(previous) = seen.get(name) {
            warn!(
                "Amber atom types {} and {} are both named '{name}'; the later type is renamed",
                previous + 1,
                index + 1
            );
            *name = format!("{name}#{}", index + 1);
        }
        let _ = seen.insert(name.clone(), index);
    }
    Ok(names)
}

fn read_inpcrd(text: &str) -> Result<Inpcrd, Error> {
    if text.contains("%FLAG") {
        read_flag_inpcrd(text)
    } else {
        read_classic_inpcrd(text)
    }
}

fn read_classic_inpcrd(text: &str) -> Result<Inpcrd, Error> {
    let mut lines = text.lines().map(|line| line.trim_end_matches('\r'));
    let _title = lines.next().ok_or(Error::from("inpcrd is empty"))?;
    let count_line = lines.next().ok_or(Error::from("inpcrd is missing the atom count"))?;
    let natom: usize = count_line
        .split_whitespace()
        .next()
        .ok_or(Error::from("inpcrd atom count is blank"))?
        .parse()
        .map_err(|_| Error::from("inpcrd atom count is not an integer"))?;
    let mut values = Vec::new();
    for line in lines {
        for token in line.split_whitespace() {
            values.push(parse_float(token)?);
        }
    }
    split_inpcrd_values(natom, &values)
}

fn read_flag_inpcrd(text: &str) -> Result<Inpcrd, Error> {
    let flags = parse_flags(text)?;
    let coordinates = if flags.contains_key("ATOM_COORDS") {
        flag_floats(&flags, "ATOM_COORDS")?
    } else {
        flag_floats(&flags, "COORDINATES")?
    };
    if coordinates.len() % 3 != 0 {
        return Err(Error::from("inpcrd coordinates are not a multiple of 3"));
    }
    let natom = coordinates.len() / 3;
    let mut values = coordinates;
    if let Some(velocities) = optional_floats(&flags, "ATOM_VELOCITIES")? {
        values.extend(velocities);
    }
    if let Some(box_values) = optional_floats(&flags, "BOX_DIMENSIONS")? {
        if box_values.len() == 4 {
            let beta = box_values[0];
            values.extend([
                box_values[1],
                box_values[2],
                box_values[3],
                90.0,
                beta,
                90.0,
            ]);
        } else {
            values.extend(box_values);
        }
    }
    split_inpcrd_values(natom, &values)
}

fn split_inpcrd_values(natom: usize, values: &[f64]) -> Result<Inpcrd, Error> {
    let coordinates_len = natom * 3;
    if values.len() < coordinates_len {
        return Err(Error::from("inpcrd does not contain a coordinate for every atom"));
    }
    let coordinates = triples(&values[..coordinates_len]);
    let rest = &values[coordinates_len..];
    let (velocities, box_values) = if rest.len() == natom * 3 {
        (triples(rest), None)
    } else if rest.len() == 6 {
        (Vec::new(), Some(six(rest)))
    } else if rest.len() == natom * 3 + 6 {
        (triples(&rest[..natom * 3]), Some(six(&rest[natom * 3..])))
    } else if rest.is_empty() {
        (Vec::new(), None)
    } else {
        return Err(Error::from(format!(
            "inpcrd has {} trailing values after the coordinates",
            rest.len()
        )));
    };
    Ok(Inpcrd {
        coordinates,
        velocities,
        cell: box_values,
    })
}

fn triples(values: &[f64]) -> Vec<[f64; 3]> {
    values.chunks(3).map(|chunk| [chunk[0], chunk[1], chunk[2]]).collect()
}

fn six(values: &[f64]) -> [f64; 6] {
    [
        values[0], values[1], values[2], values[3], values[4], values[5],
    ]
}

fn parse_flags(text: &str) -> Result<BTreeMap<String, Flag>, Error> {
    let mut flags = BTreeMap::new();
    let mut current: Option<String> = None;
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(name) = trimmed.strip_prefix("%FLAG") {
            let name = name.trim().to_ascii_uppercase();
            if name.is_empty() {
                return Err(Error::from("Amber flag is missing a name"));
            }
            let _ = flags.insert(
                name.clone(),
                Flag {
                    format: None,
                    lines: Vec::new(),
                },
            );
            current = Some(name);
        } else if trimmed.starts_with("%FORMAT") {
            let format = parse_format(trimmed)?;
            let name = current.as_ref().ok_or(Error::from("Amber %FORMAT appears before %FLAG"))?;
            flags.get_mut(name).expect("current flag was inserted").format = Some(format);
        } else if !trimmed.starts_with('%') {
            if let Some(name) = &current {
                flags
                    .get_mut(name)
                    .expect("current flag was inserted")
                    .lines
                    .push(line.to_string());
            }
        }
    }
    Ok(flags)
}

fn parse_format(spec: &str) -> Result<FieldFormat, Error> {
    let start = spec
        .find('(')
        .ok_or(Error::from(format!("Amber format '{spec}' has no parenthesis")))?;
    let end = spec
        .rfind(')')
        .ok_or(Error::from(format!("Amber format '{spec}' has no parenthesis")))?;
    let inner = spec[start + 1..end].trim();
    if inner.contains(',') {
        return Err(Error::from(format!("Amber format '{spec}' has more than one field")));
    }
    let mut digits = 0usize;
    for character in inner.chars() {
        if character.is_ascii_digit() {
            digits += 1;
        } else {
            break;
        }
    }
    if digits == 0 || digits >= inner.len() {
        return Err(Error::from(format!("Amber format '{spec}' is not count, type, width")));
    }
    let count: usize = inner[..digits]
        .parse()
        .map_err(|_| Error::from(format!("bad Amber format '{spec}'")))?;
    let kind_char = inner[digits..].chars().next().unwrap();
    let after_kind = digits + kind_char.len_utf8();
    let width_text: String =
        inner[after_kind..].chars().take_while(|c| c.is_ascii_digit()).collect();
    if width_text.is_empty() {
        return Err(Error::from(format!("Amber format '{spec}' is missing a width")));
    }
    let width: usize = width_text
        .parse()
        .map_err(|_| Error::from(format!("bad Amber format '{spec}'")))?;
    let kind = match kind_char.to_ascii_lowercase() {
        'i' => FieldKind::Integer,
        'e' | 'f' | 'g' | 'd' => FieldKind::Float,
        'a' => FieldKind::Text,
        _ => return Err(Error::from(format!("unsupported Amber format '{spec}'"))),
    };
    if count == 0 || width == 0 {
        return Err(Error::from(format!("Amber format '{spec}' has a zero count or width")));
    }
    Ok(FieldFormat { count, kind, width })
}

fn flag_fields(flags: &BTreeMap<String, Flag>, name: &str) -> Result<Vec<String>, Error> {
    let flag = flags
        .get(name)
        .ok_or_else(|| Error::from(format!("Amber topology is missing {name}")))?;
    let format = flag
        .format
        .as_ref()
        .ok_or_else(|| Error::from(format!("Amber flag {name} is missing %FORMAT")))?;
    Ok(decode_fields(&flag.lines, format))
}

fn decode_fields(lines: &[String], format: &FieldFormat) -> Vec<String> {
    let mut fields = Vec::new();
    for line in lines {
        let mut start = 0usize;
        for _ in 0..format.count {
            if start >= line.len() {
                break;
            }
            let end = (start + format.width).min(line.len());
            if end - start < format.width && line[start..end].trim().is_empty() {
                break;
            }
            fields.push(line[start..end].to_string());
            start = end;
        }
    }
    fields
}

fn flag_integers(flags: &BTreeMap<String, Flag>, name: &str) -> Result<Vec<i64>, Error> {
    expect_kind(flags, name, FieldKind::Integer)?;
    flag_fields(flags, name)?
        .into_iter()
        .filter_map(|field| {
            let field = field.trim();
            if field.is_empty() {
                None
            } else {
                Some(field.parse::<i64>().map_err(|_| {
                    Error::from(format!("{name} contains '{field}', which is not an integer"))
                }))
            }
        })
        .collect()
}

fn flag_floats(flags: &BTreeMap<String, Flag>, name: &str) -> Result<Vec<f64>, Error> {
    expect_kind(flags, name, FieldKind::Float)?;
    flag_fields(flags, name)?
        .into_iter()
        .filter_map(|field| {
            let field = field.trim();
            if field.is_empty() {
                None
            } else {
                Some(parse_float(field).map_err(|_| {
                    Error::from(format!("{name} contains '{field}', which is not a float"))
                }))
            }
        })
        .collect()
}

fn flag_text(flags: &BTreeMap<String, Flag>, name: &str) -> Result<Vec<String>, Error> {
    expect_kind(flags, name, FieldKind::Text)?;
    Ok(flag_fields(flags, name)?
        .into_iter()
        .map(|field| field.trim().to_string())
        .collect())
}

fn expect_kind(flags: &BTreeMap<String, Flag>, name: &str, kind: FieldKind) -> Result<(), Error> {
    let flag = flags
        .get(name)
        .ok_or_else(|| Error::from(format!("Amber topology is missing {name}")))?;
    let format = flag
        .format
        .as_ref()
        .ok_or_else(|| Error::from(format!("Amber flag {name} is missing %FORMAT")))?;
    if format.kind != kind {
        return Err(Error::from(format!(
            "Amber flag {name} has a format that does not match its contents"
        )));
    }
    Ok(())
}

fn optional_integers(
    flags: &BTreeMap<String, Flag>,
    name: &str,
) -> Result<Option<Vec<i64>>, Error> {
    if flags.contains_key(name) {
        Ok(Some(flag_integers(flags, name)?))
    } else {
        Ok(None)
    }
}

fn optional_text(flags: &BTreeMap<String, Flag>, name: &str) -> Result<Option<Vec<String>>, Error> {
    if flags.contains_key(name) {
        Ok(Some(flag_text(flags, name)?))
    } else {
        Ok(None)
    }
}

fn optional_floats(flags: &BTreeMap<String, Flag>, name: &str) -> Result<Option<Vec<f64>>, Error> {
    if flags.contains_key(name) {
        Ok(Some(flag_floats(flags, name)?))
    } else {
        Ok(None)
    }
}

fn parse_float(token: &str) -> Result<f64, Error> {
    let token = token.trim().replace('D', "E").replace('d', "e");
    if token.is_empty() {
        return Err(Error::from("expected a float"));
    }
    token
        .parse::<f64>()
        .map_err(|_| Error::from(format!("'{token}' is not a float")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::units;
    use gumol_core::{EnergyEvaluator, Potential};
    use std::f64::consts::PI;
    use std::fmt::Write as _;

    fn format_integers(values: &[i64]) -> String {
        let mut text = String::new();
        for (index, value) in values.iter().enumerate() {
            if index > 0 && index % 10 == 0 {
                text.push('\n');
            }
            write!(&mut text, "{value:8}").unwrap();
        }
        text.push('\n');
        text
    }

    fn format_floats(values: &[f64]) -> String {
        let mut text = String::new();
        for (index, value) in values.iter().enumerate() {
            if index > 0 && index % 5 == 0 {
                text.push('\n');
            }
            write!(&mut text, "{value:16.8E}").unwrap();
        }
        text.push('\n');
        text
    }

    fn format_text(values: &[&str]) -> String {
        let mut text = String::new();
        for (index, value) in values.iter().enumerate() {
            if index > 0 && index % 20 == 0 {
                text.push('\n');
            }
            write!(&mut text, "{value:<4}").unwrap();
        }
        text.push('\n');
        text
    }

    #[test]
    fn dihedral_scales_follow_parameter_indices_not_term_order() {
        let text = format!(
            "\
%FLAG DIHEDRAL_FORCE_CONSTANT
%FORMAT(5E16.8)
{k}\
%FLAG DIHEDRAL_PERIODICITY
%FORMAT(5E16.8)
{n}\
%FLAG DIHEDRAL_PHASE
%FORMAT(5E16.8)
{phase}\
%FLAG SCEE_SCALE_FACTOR
%FORMAT(5E16.8)
{scee}\
%FLAG SCNB_SCALE_FACTOR
%FORMAT(5E16.8)
{scnb}\
%FLAG DIHEDRALS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{terms}\
",
            k = format_floats(&[1.0, 2.0]),
            n = format_floats(&[1.0, 2.0]),
            phase = format_floats(&[0.0, 0.0]),
            scee = format_floats(&[1.2, 1.5]),
            scnb = format_floats(&[2.0, 3.0]),
            // Three instances share two parameters, in nonsequential order.
            terms = format_integers(&[0, 3, 6, 9, 2, 3, 6, 9, 12, 1, 6, 9, 12, 15, 2]),
        );
        let terms = read_dihedrals(&parse_flags(&text).unwrap()).unwrap();
        assert_eq!(terms.len(), 3);
        assert_eq!((terms[0].scee, terms[0].scnb), (1.5, 3.0));
        assert_eq!((terms[1].scee, terms[1].scnb), (1.2, 2.0));
        assert_eq!((terms[2].scee, terms[2].scnb), (1.5, 3.0));
    }

    #[test]
    fn bond_energy_uses_amber_quadratic_without_one_half() {
        let prmtop = format!(
            "\
%FLAG TITLE
%FORMAT(20a4)
test
%FLAG CHARGE
%FORMAT(5E16.8)
{charges}\
%FLAG MASS
%FORMAT(5E16.8)
{masses}\
%FLAG ATOM_TYPE_INDEX
%FORMAT(10I8)
{types}\
%FLAG NONBONDED_PARM_INDEX
%FORMAT(10I8)
{lj_index}\
%FLAG BOND_FORCE_CONSTANT
%FORMAT(5E16.8)
{bond_k}\
%FLAG BOND_EQUIL_VALUE
%FORMAT(5E16.8)
{bond_r}\
%FLAG BONDS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{bond}\
%FLAG LENNARD_JONES_ACOEF
%FORMAT(5E16.8)
{lj}\
%FLAG LENNARD_JONES_BCOEF
%FORMAT(5E16.8)
{lj}\
%FLAG AMBER_ATOM_TYPE
%FORMAT(20a4)
{names}\
",
            charges = format_floats(&[0.0, 0.0]),
            masses = format_floats(&[12.0, 12.0]),
            types = format_integers(&[1, 1]),
            lj_index = format_integers(&[1]),
            bond_k = format_floats(&[100.0]),
            bond_r = format_floats(&[1.0]),
            bond = format_integers(&[0, 3, 1]),
            lj = format_floats(&[0.0]),
            names = format_text(&["CT", "CT"]),
        );
        let inpcrd = "\
bond
       2
   0.0000000   0.0000000   0.0000000   1.2000000   0.0000000   0.0000000
";
        let system = read_amber(&prmtop, inpcrd, &AmberOptions::default()).expect("amber read");
        let energy = EnergyEvaluator::new(&system).bonds();
        let expected = units::from(4.0, "kcal/mol").unwrap();
        assert!((energy - expected).abs() / expected < 1e-12, "{energy} vs {expected}");
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "retain the complete Amber reference fixture and checks together"
    )]
    #[expect(
        clippy::float_cmp,
        reason = "the fixture requires exact zero and deterministic energy comparisons"
    )]
    fn dihedral_phase_and_lennard_jones_14_scale() {
        let half_pi = PI / 2.0;
        let prmtop = format!(
            "\
%FLAG TITLE
%FORMAT(20a4)
dihedral
%FLAG CHARGE
%FORMAT(5E16.8)
{charges}\
%FLAG MASS
%FORMAT(5E16.8)
{masses}\
%FLAG ATOM_TYPE_INDEX
%FORMAT(10I8)
{types}\
%FLAG NONBONDED_PARM_INDEX
%FORMAT(10I8)
{lj_index}\
%FLAG BOND_FORCE_CONSTANT
%FORMAT(5E16.8)
{bond_k}\
%FLAG BOND_EQUIL_VALUE
%FORMAT(5E16.8)
{bond_r}\
%FLAG BONDS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{bonds}\
%FLAG ANGLE_FORCE_CONSTANT
%FORMAT(5E16.8)
{angle_k}\
%FLAG ANGLE_EQUIL_VALUE
%FORMAT(5E16.8)
{angle_eq}\
%FLAG ANGLES_WITHOUT_HYDROGEN
%FORMAT(10I8)
{angles}\
%FLAG DIHEDRAL_FORCE_CONSTANT
%FORMAT(5E16.8)
{dihedral_k}\
%FLAG DIHEDRAL_PERIODICITY
%FORMAT(5E16.8)
{dihedral_n}\
%FLAG DIHEDRAL_PHASE
%FORMAT(5E16.8)
{dihedral_phase}\
%FLAG DIHEDRALS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{dihedrals}\
%FLAG SCEE_SCALE_FACTOR
%FORMAT(5E16.8)
{scee}\
%FLAG SCNB_SCALE_FACTOR
%FORMAT(5E16.8)
{scnb}\
%FLAG LENNARD_JONES_ACOEF
%FORMAT(5E16.8)
{lj_a}\
%FLAG LENNARD_JONES_BCOEF
%FORMAT(5E16.8)
{lj_b}\
%FLAG NUMBER_EXCLUDED_ATOMS
%FORMAT(10I8)
{nexcl}\
%FLAG EXCLUDED_ATOMS_LIST
%FORMAT(10I8)
{excl}\
%FLAG AMBER_ATOM_TYPE
%FORMAT(20a4)
{names}\
",
            charges = format_floats(&[0.0, 0.0, 0.0, 0.0]),
            masses = format_floats(&[12.0, 12.0, 12.0, 12.0]),
            types = format_integers(&[1, 1, 1, 1]),
            lj_index = format_integers(&[1]),
            bond_k = format_floats(&[1.0]),
            bond_r = format_floats(&[1.0]),
            bonds = format_integers(&[0, 3, 1, 3, 6, 1, 6, 9, 1]),
            angle_k = format_floats(&[1.0]),
            angle_eq = format_floats(&[half_pi]),
            angles = format_integers(&[0, 3, 6, 1, 3, 6, 9, 1]),
            dihedral_k = format_floats(&[2.0, 1.0, 0.5]),
            dihedral_n = format_floats(&[1.0, 2.0, 1.0]),
            dihedral_phase = format_floats(&[half_pi, 0.0, half_pi]),
            // Proper listed backwards so the canonical order reverses it,
            // a second term without another 1–4 interaction, and one improper.
            dihedrals = format_integers(&[9, 6, 3, 0, 1, 0, 3, -6, 9, 2, 3, 0, 6, -9, 3,]),
            scee = format_floats(&[1.2, 1.2, 1.2]),
            scnb = format_floats(&[2.0, 2.0, 2.0]),
            lj_a = format_floats(&[0.4]),
            lj_b = format_floats(&[0.4]),
            nexcl = format_integers(&[3, 2, 1, 1]),
            excl = format_integers(&[2, 3, 4, 3, 4, 4, 0]),
            names = format_text(&["CT", "CT", "CT", "CT"]),
        );
        let inpcrd = "\
dihedral
       4
   0.0000000   1.0000000   0.0000000   0.0000000   0.0000000   0.0000000
   1.0000000   0.0000000   0.0000000   1.0000000   0.0000000   1.0000000
  30.0000000  30.0000000  30.0000000  90.0000000  90.0000000  90.0000000
";
        let options = AmberOptions {
            cutoff: Some(8.0),
            ..AmberOptions::default()
        };
        let system = read_amber(&prmtop, inpcrd, &options).expect("amber read");
        let evaluator = EnergyEvaluator::new(&system);

        assert_eq!(system.interactions().impropers().len(), 1);
        let phi = system.dihedral(3, 2, 1, 0);
        let k1 = units::from(2.0, "kcal/mol").unwrap();
        let k2 = units::from(1.0, "kcal/mol").unwrap();
        let proper = Torsion {
            k: k1,
            n: 1,
            delta: half_pi,
        }
        .energy(phi)
            + Torsion {
                k: k2,
                n: 2,
                delta: 0.0,
            }
            .energy(phi);
        let improper_phi = system.dihedral(1, 0, 2, 3);
        let improper = Torsion {
            k: units::from(0.5, "kcal/mol").unwrap(),
            n: 1,
            delta: half_pi,
        }
        .energy(improper_phi);
        let dihedral_energy = evaluator.dihedrals();
        assert!(
            (dihedral_energy - (proper + improper)).abs() < 1e-9 * k1.abs().max(1.0),
            "dihedral {dihedral_energy} vs {}",
            proper + improper
        );
        assert!(evaluator.bonds().abs() < 1e-8);
        assert!(evaluator.angles().abs() < 1e-8);

        let r = system.distance(0, 3);
        let a = units::from(0.4, "kcal/mol").unwrap();
        let b = units::from(0.4, "kcal/mol").unwrap();
        let full = a / r.powi(12) - b / r.powi(6);
        let pairs = evaluator.pairs();
        assert!(
            (pairs - 0.5 * full).abs() <= 1e-10 * full.abs().max(1e-12),
            "{pairs} vs {}",
            0.5 * full
        );
        assert_eq!(system.energy_evaluator().pairs_tail(), 0.0);
        let shifted = read_amber_with_nonbonded_options(
            &prmtop,
            inpcrd,
            &options,
            &AmberNonbondedOptions {
                lj_energy_shift: true,
                ..AmberNonbondedOptions::default()
            },
        )
        .unwrap();
        let cutoff_energy = a / 8.0_f64.powi(12) - b / 8.0_f64.powi(6);
        assert!((shifted.energy_evaluator().pairs() - pairs + 0.5 * cutoff_energy).abs() < 1e-15);
        assert_eq!(shifted.forces(), system.forces());
        assert_eq!(shifted.virial(), system.virial());
        let interaction = shifted.pair_potential(0, 3).unwrap();
        assert!(interaction.energy(8.0 - 1e-8).abs() < 1e-12);
        assert_eq!(interaction.energy(8.0), 0.0);
        assert!(read_amber_with_nonbonded_options(
            &prmtop,
            inpcrd,
            &options,
            &AmberNonbondedOptions {
                lj_energy_shift: true,
                dispersion_correction: true,
                ..AmberNonbondedOptions::default()
            }
        )
        .is_err());
        let old_forces = system.forces();
        let old_virial = system.virial();
        let corrected = read_amber_with_dispersion(&prmtop, inpcrd, &options, true)
            .expect("periodic correction");
        let expected_tail = 2.0 * PI * 16.0 / system.volume()
            * (a / (9.0 * 8.0_f64.powi(9)) - b / (3.0 * 8.0_f64.powi(3)));
        let expected_pressure = 2.0 * PI * 16.0 / system.volume().powi(2)
            * (4.0 * a / (3.0 * 8.0_f64.powi(9)) - 2.0 * b / 8.0_f64.powi(3))
            / 3.0;
        let actual_tail = corrected.energy_evaluator().pairs_tail();
        assert!((actual_tail - expected_tail).abs() < 1e-12 * expected_tail.abs());
        let pressure_delta = (corrected.virial() - old_virial).trace() / (3.0 * system.volume());
        assert!((pressure_delta - expected_pressure).abs() < 1e-7 * expected_pressure.abs());
        assert_eq!(old_forces, corrected.forces());
        let no_box = format!("{}\n", inpcrd.lines().take(4).collect::<Vec<_>>().join("\n"));
        let error = read_amber_with_dispersion(&prmtop, &no_box, &options, true)
            .err()
            .expect("nonperiodic correction must fail");
        assert!(error.to_string().contains("requires a periodic cell"));

        // Exercise the TOML setting end-to-end through the real Amber reader.
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory =
            std::env::temp_dir().join(format!("gumol-amber-tail-{}-{unique}", std::process::id()));
        std::fs::create_dir(&directory).unwrap();
        std::fs::write(directory.join("test.prmtop"), &prmtop).unwrap();
        std::fs::write(directory.join("test.inpcrd"), inpcrd).unwrap();
        for (setting, expected) in [
            ("", 0.0),
            ("amber_lj_energy_shift = true", 0.0),
            ("amber_dispersion_correction = false", 0.0),
            ("amber_dispersion_correction = true", expected_tail),
        ] {
            let config = format!("[input]\nversion = 1\n[[systems]]\namber_prmtop = 'test.prmtop'\namber_inpcrd = 'test.inpcrd'\namber_cutoff = '8 A'\n{setting}\n");
            let input = crate::Input::from_str(directory.join("test.toml"), &config).unwrap();
            let imported = input.read_system().unwrap();
            if setting == "amber_lj_energy_shift = true" {
                assert_eq!(imported.energy_evaluator().pairs(), shifted.energy_evaluator().pairs());
            }
            assert!(
                (imported.energy_evaluator().pairs_tail() - expected).abs()
                    < 1e-12 * expected_tail.abs()
            );
        }
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn restart_velocity_uses_amber_time_unit() {
        let prmtop = format!(
            "\
%FLAG CHARGE
%FORMAT(5E16.8)
{charges}\
%FLAG MASS
%FORMAT(5E16.8)
{masses}\
%FLAG ATOM_TYPE_INDEX
%FORMAT(10I8)
{types}\
%FLAG NONBONDED_PARM_INDEX
%FORMAT(10I8)
{lj_index}\
%FLAG LENNARD_JONES_ACOEF
%FORMAT(5E16.8)
{lj}\
%FLAG LENNARD_JONES_BCOEF
%FORMAT(5E16.8)
{lj}\
%FLAG AMBER_ATOM_TYPE
%FORMAT(20a4)
{names}\
",
            charges = format_floats(&[0.0]),
            masses = format_floats(&[12.0]),
            types = format_integers(&[1]),
            lj_index = format_integers(&[1]),
            lj = format_floats(&[0.0]),
            names = format_text(&["CT"]),
        );
        let inpcrd = "\
velocity
       1
   0.0000000   0.0000000   0.0000000
   1.0000000   0.0000000   0.0000000
";
        let system = read_amber(&prmtop, inpcrd, &AmberOptions::default()).expect("amber read");
        let velocity = system.particles().velocity[0][0];
        // One Amber velocity unit is 20.455 Å/ps.
        assert!((velocity - 20.455 / 1000.0).abs() < 1e-12, "{velocity}");
    }

    #[test]
    fn noncontiguous_components_keep_prmtop_order() {
        let prmtop = format!(
            "\
%FLAG CHARGE
%FORMAT(5E16.8)
{charges}\
%FLAG MASS
%FORMAT(5E16.8)
{masses}\
%FLAG ATOM_TYPE_INDEX
%FORMAT(10I8)
{types}\
%FLAG NONBONDED_PARM_INDEX
%FORMAT(10I8)
{lj_index}\
%FLAG BOND_FORCE_CONSTANT
%FORMAT(5E16.8)
{bond_k}\
%FLAG BOND_EQUIL_VALUE
%FORMAT(5E16.8)
{bond_r}\
%FLAG BONDS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{bond}\
%FLAG LENNARD_JONES_ACOEF
%FORMAT(5E16.8)
{lj}\
%FLAG LENNARD_JONES_BCOEF
%FORMAT(5E16.8)
{lj}\
%FLAG AMBER_ATOM_TYPE
%FORMAT(20a4)
{names}\
",
            charges = format_floats(&[0.0, 0.0, 0.0]),
            masses = format_floats(&[12.0, 1.0, 14.0]),
            types = format_integers(&[1, 1, 1]),
            lj_index = format_integers(&[1]),
            bond_k = format_floats(&[50.0]),
            bond_r = format_floats(&[1.0]),
            bond = format_integers(&[0, 6, 1]),
            lj = format_floats(&[0.0]),
            names = format_text(&["CT", "HC", "N"]),
        );
        let inpcrd = "\
order
       3
   0.0000000   0.0000000   0.0000000   5.0000000   0.0000000   0.0000000
   1.0000000   0.0000000   0.0000000
";
        let system = read_amber(&prmtop, inpcrd, &AmberOptions::default()).expect("amber read");
        assert_eq!(system.size(), 3);
        assert_eq!(system.molecules().count(), 1);
        assert!((system.particles().position[1][0] - 5.0).abs() < 1e-12);
        assert!((system.particles().position[2][0] - 1.0).abs() < 1e-12);
        assert!((system.particles().mass[1] - 1.0).abs() < 1e-12);
        assert!((system.distance(0, 2) - 1.0).abs() < 1e-12);
    }

    #[test]
    #[expect(
        clippy::too_many_lines,
        reason = "retain the complete Amber reference fixture and checks together"
    )]
    #[cfg_attr(
        feature = "pme",
        expect(
            clippy::float_cmp,
            reason = "verify exact agreement between equivalent PME configurations"
        )
    )]
    fn coulomb_14_scale_matches_explicit_ewald_scale() {
        let prmtop = format!(
            "\
%FLAG CHARGE
%FORMAT(5E16.8)
{charges}\
%FLAG MASS
%FORMAT(5E16.8)
{masses}\
%FLAG ATOM_TYPE_INDEX
%FORMAT(10I8)
{types}\
%FLAG NONBONDED_PARM_INDEX
%FORMAT(10I8)
{lj_index}\
%FLAG BOND_FORCE_CONSTANT
%FORMAT(5E16.8)
{bond_k}\
%FLAG BOND_EQUIL_VALUE
%FORMAT(5E16.8)
{bond_r}\
%FLAG BONDS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{bonds}\
%FLAG DIHEDRAL_FORCE_CONSTANT
%FORMAT(5E16.8)
{dihedral_k}\
%FLAG DIHEDRAL_PERIODICITY
%FORMAT(5E16.8)
{dihedral_n}\
%FLAG DIHEDRAL_PHASE
%FORMAT(5E16.8)
{dihedral_phase}\
%FLAG DIHEDRALS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{dihedrals}\
%FLAG SCEE_SCALE_FACTOR
%FORMAT(5E16.8)
{scee}\
%FLAG SCNB_SCALE_FACTOR
%FORMAT(5E16.8)
{scnb}\
%FLAG LENNARD_JONES_ACOEF
%FORMAT(5E16.8)
{lj}\
%FLAG LENNARD_JONES_BCOEF
%FORMAT(5E16.8)
{lj}\
%FLAG NUMBER_EXCLUDED_ATOMS
%FORMAT(10I8)
{nexcl}\
%FLAG EXCLUDED_ATOMS_LIST
%FORMAT(10I8)
{excl}\
%FLAG AMBER_ATOM_TYPE
%FORMAT(20a4)
{names}\
",
            charges = format_floats(&[18.2223, 0.0, 0.0, -18.2223]),
            masses = format_floats(&[12.0, 12.0, 12.0, 12.0]),
            types = format_integers(&[1, 1, 1, 1]),
            lj_index = format_integers(&[1]),
            bond_k = format_floats(&[1.0]),
            bond_r = format_floats(&[1.5]),
            bonds = format_integers(&[0, 3, 1, 3, 6, 1, 6, 9, 1]),
            dihedral_k = format_floats(&[0.0]),
            dihedral_n = format_floats(&[1.0]),
            dihedral_phase = format_floats(&[0.0]),
            dihedrals = format_integers(&[0, 3, 6, 9, 1]),
            scee = format_floats(&[1.2]),
            scnb = format_floats(&[2.0]),
            lj = format_floats(&[0.0]),
            nexcl = format_integers(&[3, 2, 1, 1]),
            excl = format_integers(&[2, 3, 4, 3, 4, 4, 0]),
            names = format_text(&["CT", "CT", "CT", "CT"]),
        );
        let inpcrd = "\
charges
       4
   0.0000000   0.0000000   0.0000000   1.5000000   0.0000000   0.0000000
   3.0000000   0.0000000   0.0000000   4.5000000   0.0000000   0.0000000
  30.0000000  30.0000000  30.0000000  90.0000000  90.0000000  90.0000000
";
        let options = AmberOptions {
            cutoff: Some(8.0),
            ..AmberOptions::default()
        };
        let amber = read_amber(&prmtop, inpcrd, &options).expect("amber read");

        let mut reference = System::with_cell(UnitCell::ortho(30.0, 30.0, 30.0));
        for i in 0..amber.size() {
            let mut particle = Particle::with_position("CT", amber.particles().position[i]);
            particle.charge = amber.particles().charge[i];
            reference.add_molecule(Molecule::new(particle));
        }
        let mut ewald = Ewald::with_accuracy(8.0, options.ewald_accuracy, &reference);
        ewald.set_restriction(PairRestriction::Exclude13);
        let mut scales = HashMap::new();
        let _ = scales.insert((0, 3), 1.0 / 1.2);
        ewald.set_coulomb_pair_scales(scales);
        reference.set_coulomb_potential(Box::new(SharedEwald::new(ewald)));

        let amber_energy = EnergyEvaluator::new(&amber).coulomb();
        let reference_energy = EnergyEvaluator::new(&reference).coulomb();
        let scale = amber_energy.abs().max(reference_energy.abs()).max(1.0);
        assert!(
            (amber_energy - reference_energy).abs() <= 1e-12 * scale,
            "{amber_energy} vs {reference_energy}"
        );
        assert!(amber.atom_labels().is_empty());

        #[cfg(feature = "pme")]
        for (spacing, order) in [(0.7, 4), (2.2, 4), (0.7, 6), (0.7, 8)] {
            let options = AmberOptions {
                coulomb: AmberCoulomb::Pme,
                pme_spacing: spacing,
                ..options.clone()
            };
            let imported =
                read_amber_with_pme_order(&prmtop, inpcrd, &options, order).expect("Amber PME");
            if order == 6 {
                let directory = tempfile::tempdir().unwrap();
                std::fs::write(directory.path().join("fixture.prmtop"), &prmtop).unwrap();
                std::fs::write(directory.path().join("fixture.inpcrd"), inpcrd).unwrap();
                let config = "\
[input]
version = 1
[[systems]]
amber_prmtop = 'fixture.prmtop'
amber_inpcrd = 'fixture.inpcrd'
amber_cutoff = '8 A'
amber_coulomb = 'pme'
amber_pme_spacing = '0.7 A'
amber_pme_order = 6
";
                let path = directory.path().join("input.toml");
                let from_toml = crate::Input::from_str(path.clone(), config)
                    .unwrap()
                    .read_system()
                    .expect("Amber PME order from TOML");
                assert_eq!(
                    EnergyEvaluator::new(&from_toml).coulomb(),
                    EnergyEvaluator::new(&imported).coulomb()
                );
                let ewald_config =
                    config.replace("amber_coulomb = 'pme'", "amber_coulomb = 'ewald'");
                let error = crate::Input::from_str(path, &ewald_config)
                    .unwrap()
                    .read_system()
                    .err()
                    .expect("order on Ewald must fail");
                assert!(error.to_string().contains("requires amber_coulomb"));
            }
            if order == 4 {
                let default = read_amber(&prmtop, inpcrd, &options).expect("default Amber PME");
                let explicit = EnergyEvaluator::new(&imported).coulomb();
                assert_eq!(explicit, EnergyEvaluator::new(&default).coulomb());
            }
            let alpha = Ewald::with_accuracy(8.0, options.ewald_accuracy, &reference).alpha;
            let mut pme = gumol_core::Pme::new(8.0, spacing, order, Some(alpha));
            pme.set_restriction(PairRestriction::Exclude13);
            let mut scales = HashMap::new();
            let _ = scales.insert((0, 3), 1.0 / 1.2);
            pme.set_coulomb_pair_scales(scales);
            reference.set_coulomb_potential(Box::new(gumol_core::SharedPme::new(pme)));
            let actual = EnergyEvaluator::new(&imported).coulomb();
            let expected = EnergyEvaluator::new(&reference).coulomb();
            assert!((actual - expected).abs() <= 1e-12 * expected.abs().max(1.0));
            let mut actual_forces = vec![gumol_core::Vector3D::zero(); imported.size()];
            let mut expected_forces = vec![gumol_core::Vector3D::zero(); reference.size()];
            imported.coulomb_potential().unwrap().forces(&imported, &mut actual_forces);
            reference.coulomb_potential().unwrap().forces(&reference, &mut expected_forces);
            for (actual, expected) in actual_forces.iter().zip(expected_forces.iter()) {
                for axis in 0..3 {
                    assert!((actual[axis] - expected[axis]).abs() <= 1e-12);
                }
            }
        }
    }

    #[cfg(feature = "pme")]
    #[test]
    fn explicit_pme_order_requires_pme_and_a_supported_even_order() {
        let mut options = AmberOptions::default();
        let error = read_amber_with_pme_order("", "", &options, 6).err().unwrap();
        assert!(error.to_string().contains("requires the PME"));
        options.coulomb = AmberCoulomb::Pme;
        for order in [0, 1, 3, 9, 10, usize::MAX] {
            let error = read_amber_with_pme_order("", "", &options, order).err().unwrap();
            assert!(error.to_string().contains("order"));
        }
    }

    #[test]
    fn amber_rejects_invalid_pme_spacing() {
        for spacing in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let options = AmberOptions {
                pme_spacing: spacing,
                ..AmberOptions::default()
            };
            let error = read_amber("", "", &options).err().expect("invalid spacing");
            assert!(error.to_string().contains("spacing"));
        }
    }

    #[test]
    fn chemical_labels_are_kept_apart_from_the_force_field_type() {
        let prmtop = format!(
            "\
%FLAG TITLE
%FORMAT(20a4)
labels
%FLAG CHARGE
%FORMAT(5E16.8)
{charges}\
%FLAG MASS
%FORMAT(5E16.8)
{masses}\
%FLAG ATOM_TYPE_INDEX
%FORMAT(10I8)
{types}\
%FLAG NONBONDED_PARM_INDEX
%FORMAT(10I8)
{lj_index}\
%FLAG BOND_FORCE_CONSTANT
%FORMAT(5E16.8)
{bond_k}\
%FLAG BOND_EQUIL_VALUE
%FORMAT(5E16.8)
{bond_r}\
%FLAG BONDS_WITHOUT_HYDROGEN
%FORMAT(10I8)
{bond}\
%FLAG LENNARD_JONES_ACOEF
%FORMAT(5E16.8)
{lj}\
%FLAG LENNARD_JONES_BCOEF
%FORMAT(5E16.8)
{lj}\
%FLAG AMBER_ATOM_TYPE
%FORMAT(20a4)
{types_names}\
%FLAG ATOM_NAME
%FORMAT(20a4)
{atom_names}\
%FLAG RESIDUE_LABEL
%FORMAT(20a4)
{residues}\
%FLAG RESIDUE_POINTER
%FORMAT(10I8)
{pointers}\
%FLAG ATOMIC_NUMBER
%FORMAT(10I8)
{numbers}\
",
            charges = format_floats(&[0.0, 0.0, 0.0]),
            masses = format_floats(&[12.0, 14.0, 16.0]),
            types = format_integers(&[1, 2, 3]),
            lj_index = format_integers(&[1, 1, 1, 1, 1, 1, 1, 1, 1]),
            bond_k = format_floats(&[1.0]),
            bond_r = format_floats(&[1.0]),
            bond = format_integers(&[0, 3, 1]),
            lj = format_floats(&[0.0]),
            types_names = format_text(&["CX", "N", "O"]),
            atom_names = format_text(&["CA", "N", "O"]),
            residues = format_text(&["ALA", "GLY"]),
            pointers = format_integers(&[1, 3]),
            numbers = format_integers(&[6, 7, 8]),
        );
        let inpcrd = "\
labels
       3
   0.0000000   0.0000000   0.0000000   1.0000000   0.0000000   0.0000000
   2.0000000   0.0000000   0.0000000
";
        let system = read_amber(&prmtop, inpcrd, &AmberOptions::default()).expect("labels");
        assert_eq!(system.particles().name[0], "CX");
        assert_eq!(system.atom_labels()[0].atom, "CA");
        assert_eq!(system.atom_labels()[0].residue, "ALA");
        assert_eq!(system.atom_labels()[0].residue_number, 1);
        assert_eq!(system.atom_labels()[0].atomic_number, 6);
        assert_eq!(system.atom_labels()[2].residue, "GLY");
        assert_eq!(system.atom_labels()[2].residue_number, 2);
        assert_eq!(system.atom_labels()[2].atomic_number, 8);
    }
}
