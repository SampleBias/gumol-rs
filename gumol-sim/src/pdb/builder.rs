// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};

use super::library::{self, BackboneGeometry, LibraryResidue};
use super::records::{self, PdbRecords, RawAtom};
use super::topology::{AtomRecord, BondSource, Gap, Residue, ResidueKind, Structure, Topology};
use super::PdbError;

/// Options for a native PDB read.
#[derive(Clone, Copy, Debug, Default)]
pub struct ReadOptions {
    /// Copy library formal charges onto particles.
    pub formal_charges: bool,
    /// Add +1 at each chain start and −1 at each chain end.
    pub charged_termini: bool,
}

/// Request for an extended peptide.
#[derive(Clone, Debug)]
pub struct PeptideRequest {
    /// One-letter sequence.
    pub sequence: String,
    /// Must be `extended` in this version.
    pub conformation: String,
    /// Cubic cell length in Ångströms. The peptide is centered in it.
    pub box_angstrom: Option<f64>,
    /// Use the formal-charge model, including charged ends when asked.
    pub charged_termini: bool,
}

/// Read a PDB file from disk.
pub fn read_pdb_path(path: &Path, options: ReadOptions) -> Result<Structure, PdbError> {
    let text = fs::read_to_string(path).map_err(|err| PdbError::new(format!("{err}")))?;
    read_pdb(&text, options)
}

/// Read PDB text with the native reader.
pub fn read_pdb(text: &str, options: ReadOptions) -> Result<Structure, PdbError> {
    let records = records::parse_pdb(text)?;
    assemble(&records, options)
}

/// Build an extended peptide. Side chains stop at CB. `side_chains` is `cb_only`.
pub fn build_peptide(request: &PeptideRequest) -> Result<Structure, PdbError> {
    if request.sequence.is_empty() {
        return Err(PdbError::new("peptide sequence is empty"));
    }
    if request.conformation != "extended" {
        return Err(PdbError::new("only conformation 'extended' is available"));
    }
    let geometry = library::backbone()?;
    if (geometry.phi_deg - -135.0).abs() > 1.0e-9 || (geometry.psi_deg - 135.0).abs() > 1.0e-9 {
        return Err(PdbError::new("extended geometry must be φ = −135° and ψ = 135°"));
    }
    let names = request
        .sequence
        .chars()
        .map(library::one_letter)
        .collect::<Result<Vec<_>, _>>()?;
    let placed = place_extended(&names, &geometry);
    let mut atoms = Vec::new();
    let mut serial = 1_i32;
    for (index, residue_name) in names.iter().enumerate() {
        for (name, position) in &placed[index] {
            atoms.push(RawAtom {
                serial,
                name: align_name(name),
                alt_loc: String::new(),
                residue_name: format!("{residue_name:<3}"),
                chain: "A".to_string(),
                sequence: (index as i32) + 1,
                insertion: String::new(),
                position: *position,
                occupancy: 1.0,
                b_factor: 0.0,
                element: element_of(name),
                charge: None,
                model: 1,
            });
            serial += 1;
        }
    }
    let cell = match request.box_angstrom {
        Some(length) if length > 0.0 => {
            center(&mut atoms, length);
            Some(UnitCell::cubic(length))
        }
        Some(_) => return Err(PdbError::new("peptide box length must be positive")),
        None => None,
    };
    let records = PdbRecords {
        atoms,
        alt_loc_dropped: 0,
        models: 1,
        cell,
        has_cryst1: request.box_angstrom.is_some(),
        conect: Vec::new(),
    };
    assemble(
        &records,
        ReadOptions {
            formal_charges: request.charged_termini,
            charged_termini: request.charged_termini,
        },
    )
}

fn assemble(records: &PdbRecords, options: ReadOptions) -> Result<Structure, PdbError> {
    let library = library::residues()?;
    let residues = group_residues(&records.atoms, &library);
    let serial_to_index = records
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.serial, index))
        .collect::<HashMap<_, _>>();
    let (bond_pairs, source, gaps) = if records.conect.is_empty() {
        let (bonds, gaps) = library_bonds(&records.atoms, &residues, &library);
        (bonds, BondSource::ResidueLibrary, gaps)
    } else {
        (
            conect_bonds(&records.conect, &serial_to_index)?,
            BondSource::Conect,
            sequence_gaps(&residues),
        )
    };
    let components = components(records.atoms.len(), &bond_pairs);
    let mut system = System::with_cell(records.cell.unwrap_or_else(UnitCell::infinite));
    let mut system_index = vec![0_usize; records.atoms.len()];
    let mut next = 0_usize;
    for component in components {
        let mut molecule = Molecule::new(particle_of(&records.atoms[component[0]]));
        let mut local = HashMap::new();
        let _ = local.insert(component[0], 0_usize);
        system_index[component[0]] = next;
        next += 1;
        for &atom_index in component.iter().skip(1) {
            molecule.push_unbonded(particle_of(&records.atoms[atom_index]));
            let local_index = molecule.size() - 1;
            let _ = local.insert(atom_index, local_index);
            system_index[atom_index] = next;
            next += 1;
        }
        for &(left, right) in &bond_pairs {
            if let (Some(&i), Some(&j)) = (local.get(&left), local.get(&right)) {
                molecule.add_bond(i, j);
            }
        }
        system.add_molecule(molecule);
    }
    let mut topology_residues = Vec::new();
    for residue in &residues {
        let mut atoms = Vec::new();
        for &index in &residue.indexes {
            let raw = &records.atoms[index];
            atoms.push(AtomRecord {
                name: raw.name.clone(),
                alt_loc: raw.alt_loc.clone(),
                element: raw.element.clone(),
                position: raw.position,
                occupancy: raw.occupancy,
                b_factor: raw.b_factor,
                system_index: system_index[index],
            });
        }
        topology_residues.push(Residue {
            name: residue.name.clone(),
            chain: residue.chain.clone(),
            sequence: residue.sequence,
            insertion: residue.insertion.clone(),
            kind: residue.kind,
            formal_charge: residue.formal_charge,
            atoms,
        });
    }
    if options.formal_charges {
        apply_formal_charges(&mut system, &topology_residues, options.charged_termini);
    }
    // A charge column on the ATOM line is the charge stored for this structure.
    // It replaces a library formal charge when both are present.
    for (raw_index, raw) in records.atoms.iter().enumerate() {
        if let Some(charge) = raw.charge {
            let index = system_index[raw_index];
            system.particles_mut().charge[index] = charge;
        }
    }
    let bonds = bond_pairs
        .iter()
        .map(|&(left, right)| (system_index[left], system_index[right]))
        .collect();
    Ok(Structure {
        system,
        topology: Topology {
            residues: topology_residues,
            gaps,
            models: records.models,
            alt_loc_dropped: records.alt_loc_dropped,
            bond_source: source,
            bonds,
            has_cryst1: records.has_cryst1,
        },
    })
}

struct GroupedResidue {
    name: String,
    chain: String,
    sequence: i32,
    insertion: String,
    kind: ResidueKind,
    formal_charge: i32,
    indexes: Vec<usize>,
}

fn group_residues(
    atoms: &[RawAtom],
    library: &HashMap<String, LibraryResidue>,
) -> Vec<GroupedResidue> {
    let mut residues = Vec::new();
    for (index, atom) in atoms.iter().enumerate() {
        let key = (
            atom.chain.clone(),
            atom.sequence,
            atom.insertion.clone(),
            atom.residue_name.clone(),
        );
        let same = residues.last().is_some_and(|residue: &GroupedResidue| {
            residue.chain == key.0
                && residue.sequence == key.1
                && residue.insertion == key.2
                && residue.name == key.3
        });
        if !same {
            let lookup = atom.residue_name.trim().to_ascii_uppercase();
            let (kind, charge) = if let Some(entry) = library.get(&lookup) {
                (ResidueKind::Standard, entry.formal_charge)
            } else if matches!(lookup.as_str(), "HOH" | "WAT" | "SOL") {
                (ResidueKind::Solvent, 0)
            } else {
                (ResidueKind::Other, 0)
            };
            residues.push(GroupedResidue {
                name: atom.residue_name.clone(),
                chain: atom.chain.clone(),
                sequence: atom.sequence,
                insertion: atom.insertion.clone(),
                kind,
                formal_charge: charge,
                indexes: Vec::new(),
            });
        }
        residues.last_mut().expect("residue").indexes.push(index);
    }
    residues
}

fn library_bonds(
    atoms: &[RawAtom],
    residues: &[GroupedResidue],
    library: &HashMap<String, LibraryResidue>,
) -> (Vec<(usize, usize)>, Vec<Gap>) {
    let mut bonds = Vec::new();
    for residue in residues {
        let Some(entry) = library.get(&residue.name.trim().to_ascii_uppercase()) else {
            continue;
        };
        for (left, right) in &entry.bonds {
            if let (Some(i), Some(j)) =
                (atom_named(atoms, residue, left), atom_named(atoms, residue, right))
            {
                bonds.push(ordered(i, j));
            }
        }
    }
    let mut gaps = Vec::new();
    for pair in residues.windows(2) {
        if pair[0].chain != pair[1].chain {
            continue;
        }
        let consecutive =
            pair[1].sequence == pair[0].sequence + 1 && pair[0].insertion == pair[1].insertion;
        if !consecutive {
            gaps.push(gap_between(&pair[0], &pair[1]));
            continue;
        }
        let close =
            peptide_distance(atoms, &pair[0], &pair[1]).is_some_and(|distance| distance <= 1.8);
        let standard =
            pair[0].kind == ResidueKind::Standard && pair[1].kind == ResidueKind::Standard;
        if standard && close {
            if let (Some(carbon), Some(nitrogen)) =
                (atom_named(atoms, &pair[0], "C"), atom_named(atoms, &pair[1], "N"))
            {
                bonds.push(ordered(carbon, nitrogen));
            }
        } else if standard {
            gaps.push(gap_between(&pair[0], &pair[1]));
        }
    }
    (bonds, gaps)
}

fn peptide_distance(
    atoms: &[RawAtom],
    left: &GroupedResidue,
    right: &GroupedResidue,
) -> Option<f64> {
    let carbon = atom_named(atoms, left, "C")?;
    let nitrogen = atom_named(atoms, right, "N")?;
    Some((atoms[carbon].position - atoms[nitrogen].position).norm())
}

fn gap_between(left: &GroupedResidue, right: &GroupedResidue) -> Gap {
    Gap {
        chain: left.chain.clone(),
        left_sequence: left.sequence,
        right_sequence: right.sequence,
    }
}

fn atom_named(atoms: &[RawAtom], residue: &GroupedResidue, name: &str) -> Option<usize> {
    residue.indexes.iter().copied().find(|&index| atoms[index].name.trim() == name)
}

fn sequence_gaps(residues: &[GroupedResidue]) -> Vec<Gap> {
    let mut gaps = Vec::new();
    for pair in residues.windows(2) {
        if pair[0].chain != pair[1].chain {
            continue;
        }
        let consecutive =
            pair[1].sequence == pair[0].sequence + 1 && pair[0].insertion == pair[1].insertion;
        if !consecutive {
            gaps.push(Gap {
                chain: pair[0].chain.clone(),
                left_sequence: pair[0].sequence,
                right_sequence: pair[1].sequence,
            });
        }
    }
    gaps
}

fn conect_bonds(
    conect: &[(i32, i32)],
    serials: &HashMap<i32, usize>,
) -> Result<Vec<(usize, usize)>, PdbError> {
    let mut bonds = Vec::new();
    for &(left, right) in conect {
        let Some(&i) = serials.get(&left) else {
            return Err(PdbError::new(format!("CONECT serial {left} is not a kept atom")));
        };
        let Some(&j) = serials.get(&right) else {
            return Err(PdbError::new(format!("CONECT serial {right} is not a kept atom")));
        };
        bonds.push(ordered(i, j));
    }
    bonds.sort_unstable();
    bonds.dedup();
    Ok(bonds)
}

fn ordered(left: usize, right: usize) -> (usize, usize) {
    if left < right {
        (left, right)
    } else {
        (right, left)
    }
}

fn find_root(parent: &mut [usize], mut index: usize) -> usize {
    while parent[index] != index {
        parent[index] = parent[parent[index]];
        index = parent[index];
    }
    index
}

fn components(atom_count: usize, bonds: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..atom_count).collect();
    for &(left, right) in bonds {
        let left = find_root(&mut parent, left);
        let right = find_root(&mut parent, right);
        if left != right {
            parent[right] = left;
        }
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for index in 0..atom_count {
        groups.entry(find_root(&mut parent, index)).or_default().push(index);
    }
    let mut components: Vec<Vec<usize>> = groups.into_values().collect();
    for component in &mut components {
        component.sort_unstable();
    }
    components.sort_by_key(|component| component[0]);
    components
}

fn particle_of(atom: &RawAtom) -> Particle {
    let mut particle = Particle::with_position(atom.element.clone(), atom.position);
    particle.charge = 0.0;
    particle
}

fn apply_formal_charges(system: &mut System, residues: &[Residue], charged_termini: bool) {
    let mut chains: Vec<&str> = Vec::new();
    for residue in residues {
        if !chains.contains(&residue.chain.as_str()) {
            chains.push(residue.chain.as_str());
        }
    }
    for chain in chains {
        let members: Vec<_> = residues.iter().filter(|residue| residue.chain == chain).collect();
        let last = members.len().saturating_sub(1);
        for (offset, residue) in members.iter().enumerate() {
            if residue.kind != ResidueKind::Standard {
                continue;
            }
            let mut extra_n = 0;
            let mut extra_c = 0;
            if charged_termini && offset == 0 {
                extra_n = 1;
            }
            if charged_termini && offset == last {
                extra_c = -1;
            }
            if let Some(atom) = residue.atoms.iter().find(|atom| atom.name.trim() == "N") {
                system.particles_mut().charge[atom.system_index] +=
                    f64::from(residue.formal_charge + extra_n);
            } else if let Some(atom) = residue.atoms.first() {
                system.particles_mut().charge[atom.system_index] +=
                    f64::from(residue.formal_charge + extra_n);
            }
            if extra_c != 0 {
                if let Some(atom) = residue.atoms.iter().find(|atom| atom.name.trim() == "C") {
                    system.particles_mut().charge[atom.system_index] += f64::from(extra_c);
                }
            }
        }
    }
}

fn align_name(name: &str) -> String {
    if name.len() >= 4 {
        return name.chars().take(4).collect();
    }
    if name.len() == 2
        && element_of(name).chars().count() == 2
        && name != "CA"
        && name != "CB"
        && name != "CD"
        && name != "CE"
        && name != "CG"
    {
        return format!("{name:<4}");
    }
    format!(" {name:<3}")
}

fn element_of(name: &str) -> String {
    name.chars().next().unwrap_or('C').to_string()
}

fn center(atoms: &mut [RawAtom], length: f64) {
    if atoms.is_empty() {
        return;
    }
    let mut mean = Vector3D::zero();
    for atom in atoms.iter() {
        mean += atom.position;
    }
    mean /= atoms.len() as f64;
    let shift = Vector3D::new(length / 2.0, length / 2.0, length / 2.0) - mean;
    for atom in atoms.iter_mut() {
        atom.position += shift;
    }
}

fn place_extended(names: &[&str], geometry: &BackboneGeometry) -> Vec<Vec<(String, Vector3D)>> {
    let phi = geometry.phi_deg.to_radians();
    let psi = geometry.psi_deg.to_radians();
    let omega = geometry.omega_deg.to_radians();
    let angle_n_ca_c = geometry.angle_n_ca_c.to_radians();
    let angle_ca_c_n = geometry.angle_ca_c_n.to_radians();
    let angle_c_n_ca = geometry.angle_c_n_ca.to_radians();
    let angle_ca_c_o = geometry.angle_ca_c_o.to_radians();
    let mut backbone: Vec<(Vector3D, Vector3D, Vector3D)> = Vec::new();
    let nitrogen = Vector3D::new(0.0, 0.0, 0.0);
    let alpha = Vector3D::new(geometry.n_ca, 0.0, 0.0);
    let turn = std::f64::consts::PI - angle_n_ca_c;
    let carbonyl =
        alpha + Vector3D::new(geometry.ca_c * turn.cos(), geometry.ca_c * turn.sin(), 0.0);
    backbone.push((nitrogen, alpha, carbonyl));
    for _ in 1..names.len() {
        let (prev_n, prev_ca, prev_c) = backbone[backbone.len() - 1];
        let next_n = place(prev_n, prev_ca, prev_c, geometry.c_n, angle_ca_c_n, psi);
        let next_ca = place(prev_ca, prev_c, next_n, geometry.n_ca, angle_c_n_ca, omega);
        let next_c = place(prev_c, next_n, next_ca, geometry.ca_c, angle_n_ca_c, phi);
        backbone.push((next_n, next_ca, next_c));
    }
    let mut residues = Vec::new();
    for (index, name) in names.iter().enumerate() {
        let (nitrogen_at, alpha_at, carbonyl_at) = backbone[index];
        let oxygen = place(
            nitrogen_at,
            alpha_at,
            carbonyl_at,
            geometry.c_o,
            angle_ca_c_o,
            psi - std::f64::consts::PI,
        );
        let mut atoms = vec![
            ("N".to_string(), nitrogen_at),
            ("CA".to_string(), alpha_at),
            ("C".to_string(), carbonyl_at),
            ("O".to_string(), oxygen),
        ];
        if *name != "GLY" {
            let beta = place(
                nitrogen_at,
                carbonyl_at,
                alpha_at,
                geometry.ca_cb,
                110.5_f64.to_radians(),
                122.6_f64.to_radians(),
            );
            atoms.push(("CB".to_string(), beta));
        }
        residues.push(atoms);
    }
    residues
}

/// Place `d` given `a-b-c`, a bond length `c-d`, an angle `b-c-d`, and a dihedral `a-b-c-d`.
fn place(a: Vector3D, b: Vector3D, c: Vector3D, bond: f64, angle: f64, torsion: f64) -> Vector3D {
    let bc = c - b;
    let ab = b - a;
    let bc_hat = bc.normalized();
    let normal = (ab ^ bc).normalized();
    let in_plane = bc_hat ^ normal;
    // The in-plane axis is the trans direction, so a dihedral of π − θ in that
    // frame is the angle `UnitCell::dihedral` reports.
    c - bc_hat * (bond * angle.cos()) - in_plane * (bond * angle.sin() * torsion.cos())
        + normal * (bond * angle.sin() * torsion.sin())
}
