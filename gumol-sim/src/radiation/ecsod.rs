// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Extracellular Superoxide Dismutase (EC-SOD / SOD3) coarse-grained library.
//!
//! EC-SOD is a tetrameric Cu,Zn-containing metalloenzyme that catalyzes
//! superoxide dismutation in the extracellular space:
//!
//!   2 O₂⁻• + 2H⁺ → H₂O₂ + O₂
//!
//! at near-diffusion-limited rates (k_cat/K_m ≈ 2×10⁹ M⁻¹s⁻¹).  It is
//! the primary extracellular defense against oxidative stress and is a key
//! target for radioprotection studies.
//!
//! # Coarse-grained model
//!
//! Full atomistic simulation of EC-SOD (~960 residues per tetramer) at the
//! timescales relevant to radiation damage (µs–ms) is computationally
//! prohibitive. This module provides a **domain-level coarse-grained (CG)
//! model** where each bead represents a functional domain (~20-60 residues):
//!
//! | Bead    | Domain                   | Residues  | Role                          |
//! |---------|--------------------------|-----------|-------------------------------|
//! | NTERM   | N-terminal               | 1-44      | Flexible linker               |
//! | GLYCO   | Glycosylation site       | 45-89     | Structural, shields protein   |
//! | BETA1   | β-barrel lobe 1          | 90-120    | Structural scaffold           |
//! | CUZN    | Cu,Zn active site        | 121-165   | Catalytic center              |
//! | BETA2   | β-barrel lobe 2          | 166-195   | Structural scaffold           |
//! | DIMER   | Dimerization interface    | 196-210   | Tetramer assembly             |
//! | HBD     | Heparin-binding domain   | 211-240   | ECM anchoring, localization   |
//!
//! Seven beads per monomer × 4 monomers = 28 beads for the full tetramer.
//!
//! # Functionality
//!
//! - [`EcSODModel`] -- CG topology and force field definition.
//! - [`EcSODInstance`] -- A single EC-SOD molecule placed in the system,
//!   tracking active-site integrity and catalytic capacity.
//! - [`EcSODPopulation`] -- Collection of EC-SOD instances providing
//!   spatially-resolved protection metrics.
//! - [`DamageState`] -- Per-molecule damage classification.
//!
//! # Integration with radical kinetics
//!
//! The population provides [`local_sod_concentration`][EcSODPopulation::local_sod_concentration]
//! which feeds into [`RadicalKinetics`](super::RadicalKinetics) for
//! spatially-resolved superoxide scavenging.

use gumol_core::{
    Harmonic, LennardJones, Molecule, PairInteraction, Particle, System, Vector3D,
};
use log::info;

use super::radicals::RadicalInventory;

// ─────────────────────────────── bead types ───────────────────────────────

/// CG bead identifiers for the EC-SOD domain model.
///
/// Each variant maps to a particle name string used in the force field
/// lookup (e.g. `"CUZN"` for the active-site bead).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SODBeadType {
    /// N-terminal flexible region.
    NTerm,
    /// Glycosylation domain.
    Glyco,
    /// β-barrel structural lobe 1.
    Beta1,
    /// Cu,Zn active-site domain — the catalytic center.
    CuZn,
    /// β-barrel structural lobe 2.
    Beta2,
    /// Dimerization / tetramerization interface.
    Dimer,
    /// Heparin-binding domain (C-terminal, ECM anchor).
    HBD,
}

impl SODBeadType {
    /// Particle name string for the force field.
    pub fn name(&self) -> &'static str {
        match self {
            SODBeadType::NTerm => "NTERM",
            SODBeadType::Glyco => "GLYCO",
            SODBeadType::Beta1 => "BETA1",
            SODBeadType::CuZn  => "CUZN",
            SODBeadType::Beta2 => "BETA2",
            SODBeadType::Dimer => "DIMER",
            SODBeadType::HBD   => "HBD",
        }
    }

    /// Approximate mass of this domain in atomic mass units.
    ///
    /// Derived from average amino acid mass (110 Da) × residue count.
    pub fn mass_amu(&self) -> f64 {
        match self {
            SODBeadType::NTerm => 4840.0,   // ~44 residues
            SODBeadType::Glyco => 4950.0,   // ~45 residues
            SODBeadType::Beta1 => 3410.0,   // ~31 residues
            SODBeadType::CuZn  => 4950.0,   // ~45 residues + Cu + Zn
            SODBeadType::Beta2 => 3300.0,   // ~30 residues
            SODBeadType::Dimer => 1650.0,   // ~15 residues
            SODBeadType::HBD   => 3300.0,   // ~30 residues
        }
    }

    /// Effective radius of the bead (Å) for non-bonded interactions.
    pub fn radius(&self) -> f64 {
        match self {
            SODBeadType::NTerm => 12.0,
            SODBeadType::Glyco => 13.0,
            SODBeadType::Beta1 => 11.0,
            SODBeadType::CuZn  => 12.0,
            SODBeadType::Beta2 => 11.0,
            SODBeadType::Dimer => 8.0,
            SODBeadType::HBD   => 10.0,
        }
    }

    /// Whether this bead is the catalytic active site.
    pub fn is_active_site(&self) -> bool {
        matches!(self, SODBeadType::CuZn)
    }

    /// Ordered list of bead types for one EC-SOD monomer.
    pub fn monomer_sequence() -> &'static [SODBeadType] {
        &[
            SODBeadType::NTerm,
            SODBeadType::Glyco,
            SODBeadType::Beta1,
            SODBeadType::CuZn,
            SODBeadType::Beta2,
            SODBeadType::Dimer,
            SODBeadType::HBD,
        ]
    }
}

impl std::fmt::Display for SODBeadType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.name())
    }
}

/// Number of beads per EC-SOD monomer.
pub const BEADS_PER_MONOMER: usize = 7;

/// Index of the CuZn active-site bead within a monomer (0-based).
pub const ACTIVE_SITE_INDEX: usize = 3;

// ─────────────────────────────── CG model ─────────────────────────────────

/// EC-SOD coarse-grained model definition.
///
/// Holds the topology and force-field parameters for building EC-SOD CG
/// molecules and registering their potentials with a [`System`].
///
/// # Example
///
/// ```ignore
/// use gumol_core::{System, UnitCell};
/// use gumol_sim::radiation::ecsod::EcSODModel;
///
/// let mut system = System::with_cell(UnitCell::cubic(200.0));
/// let model = EcSODModel::new();
///
/// // Add a tetramer at the center of the box
/// let instance = model.add_tetramer(&mut system, [100.0, 100.0, 100.0]);
///
/// // Register CG force field
/// model.register_potentials(&mut system);
/// ```
pub struct EcSODModel {
    /// Spring constant for backbone bonds (kcal/mol/Å²).
    pub bond_k: f64,
    /// Equilibrium bond length between consecutive beads (Å).
    pub bond_r0: f64,
    /// Spring constant for backbone angles (kcal/mol/rad²).
    pub angle_k: f64,
    /// Equilibrium backbone angle (radians).
    pub angle_theta0: f64,
    /// Non-bonded interaction well depth ε (kcal/mol).
    pub nb_epsilon: f64,
    /// Cutoff for non-bonded interactions (Å).
    pub nb_cutoff: f64,
    /// Spring constant for inter-monomer dimer bonds (kcal/mol/Å²).
    pub dimer_bond_k: f64,
    /// Equilibrium distance for dimer bonds (Å).
    pub dimer_bond_r0: f64,
    /// Capture radius within which SOD scavenges superoxide (Å).
    pub scavenging_radius: f64,
}

impl EcSODModel {
    /// Create a model with default parameters.
    ///
    /// Parameters are calibrated against MARTINI CG force field conventions
    /// scaled to the domain-level bead size.
    pub fn new() -> EcSODModel {
        EcSODModel {
            bond_k: 5.0,
            bond_r0: 20.0,
            angle_k: 2.0,
            angle_theta0: std::f64::consts::PI * 150.0 / 180.0, // 150°
            nb_epsilon: 0.5,
            nb_cutoff: 40.0,
            dimer_bond_k: 3.0,
            dimer_bond_r0: 25.0,
            scavenging_radius: 50.0, // ~5 nm
        }
    }

    /// Build a single EC-SOD monomer [`Molecule`] centered at the origin.
    ///
    /// The backbone is laid along the x-axis with beads separated by
    /// `bond_r0`.  Returns the molecule and the index of the CuZn bead
    /// within it.
    pub fn build_monomer(&self) -> Molecule {
        let seq = SODBeadType::monomer_sequence();
        let first = &seq[0];
        let mut p0 = Particle::new(first.name());
        p0.mass = first.mass_amu();
        p0.position = Vector3D::zero();
        let mut molecule = Molecule::new(p0);

        for (i, bead_type) in seq.iter().enumerate().skip(1) {
            let mut p = Particle::new(bead_type.name());
            p.mass = bead_type.mass_amu();
            p.position = Vector3D::new(i as f64 * self.bond_r0, 0.0, 0.0);
            molecule.add_particle_bonded_to(i - 1, p);
        }

        molecule
    }

    /// Add a single EC-SOD monomer to the system at the given position.
    ///
    /// Returns an [`EcSODInstance`] tracking this monomer.
    pub fn add_monomer(
        &self,
        system: &mut System,
        center: [f64; 3],
    ) -> EcSODInstance {
        let molecule = self.build_monomer();
        let n_beads = BEADS_PER_MONOMER;
        let first_atom = system.size();

        // Compute monomer center-of-mass offset to place at `center`
        let backbone_length = (n_beads - 1) as f64 * self.bond_r0;
        let offset = Vector3D::new(
            center[0] - backbone_length / 2.0,
            center[1],
            center[2],
        );

        // Offset each particle position
        let mut mol = molecule;
        for p in mol.particles_mut().position.iter_mut() {
            *p += offset;
        }

        system.add_molecule(mol);

        EcSODInstance {
            first_atom_index: first_atom,
            n_beads,
            n_monomers: 1,
            active_site_indices: vec![first_atom + ACTIVE_SITE_INDEX],
            damage_state: DamageState::Intact,
            catalytic_fraction: 1.0,
        }
    }

    /// Add an EC-SOD tetramer to the system at the given position.
    ///
    /// The four monomers are arranged in a roughly tetrahedral configuration
    /// with their DIMER beads facing inward and connected by inter-monomer
    /// bonds.
    ///
    /// Returns an [`EcSODInstance`] tracking the full tetramer.
    pub fn add_tetramer(
        &self,
        system: &mut System,
        center: [f64; 3],
    ) -> EcSODInstance {
        let first_atom = system.size();

        // Tetrahedral arrangement offsets (Å)
        let offset_scale = 30.0;
        let offsets = [
            [ 1.0,  1.0,  1.0],
            [ 1.0, -1.0, -1.0],
            [-1.0,  1.0, -1.0],
            [-1.0, -1.0,  1.0],
        ];

        let mut active_sites = Vec::with_capacity(4);

        for (chain, off) in offsets.iter().enumerate() {
            let monomer_center = [
                center[0] + off[0] * offset_scale,
                center[1] + off[1] * offset_scale,
                center[2] + off[2] * offset_scale,
            ];

            let mol = self.build_monomer();
            let chain_start = system.size();

            let backbone_length = (BEADS_PER_MONOMER - 1) as f64 * self.bond_r0;
            let pos_offset = Vector3D::new(
                monomer_center[0] - backbone_length / 2.0,
                monomer_center[1],
                monomer_center[2],
            );

            // Orient each monomer along a different axis for structural variety
            let mut positioned = mol;
            for (i, p) in positioned.particles_mut().position.iter_mut().enumerate() {
                let base = Vector3D::new(i as f64 * self.bond_r0, 0.0, 0.0);
                let rotated = match chain {
                    0 => base,
                    1 => Vector3D::new(base[0], base[0] * 0.01, base[0] * 0.01),
                    2 => Vector3D::new(base[0] * 0.01, base[0], base[0] * 0.01),
                    _ => Vector3D::new(base[0] * 0.01, base[0] * 0.01, base[0]),
                };
                *p = rotated + pos_offset;
            }

            system.add_molecule(positioned);
            active_sites.push(chain_start + ACTIVE_SITE_INDEX);

            // Connect DIMER beads between monomers
            if chain > 0 {
                let prev_dimer = first_atom + (chain - 1) * BEADS_PER_MONOMER + 5; // DIMER = index 5
                let curr_dimer = chain_start + 5;
                let _ = system.add_bond(prev_dimer, curr_dimer);
            }
        }

        // Close the tetramer ring: connect last DIMER to first
        let last_dimer = first_atom + 3 * BEADS_PER_MONOMER + 5;
        let first_dimer = first_atom + 5;
        let _ = system.add_bond(last_dimer, first_dimer);

        info!(
            "Added EC-SOD tetramer at ({:.1}, {:.1}, {:.1}): atoms {}-{}, {} active sites",
            center[0], center[1], center[2],
            first_atom,
            system.size() - 1,
            active_sites.len(),
        );

        EcSODInstance {
            first_atom_index: first_atom,
            n_beads: 4 * BEADS_PER_MONOMER,
            n_monomers: 4,
            active_site_indices: active_sites,
            damage_state: DamageState::Intact,
            catalytic_fraction: 1.0,
        }
    }

    /// Register all CG potentials for EC-SOD beads with the system.
    ///
    /// Sets up:
    /// - Backbone bond potentials (consecutive beads within a monomer)
    /// - Inter-monomer dimer bond potentials
    /// - Backbone angle potentials
    /// - Non-bonded pair potentials between all SOD bead types
    pub fn register_potentials(&self, system: &mut System) {
        let seq = SODBeadType::monomer_sequence();

        // Bond potentials between consecutive beads
        for pair in seq.windows(2) {
            let (a, b) = (pair[0].name(), pair[1].name());
            system.set_bond_potential(
                (a, b),
                Box::new(Harmonic {
                    k: self.bond_k,
                    x0: self.bond_r0,
                }),
            );
        }

        // Dimer-Dimer inter-monomer bonds
        system.set_bond_potential(
            ("DIMER", "DIMER"),
            Box::new(Harmonic {
                k: self.dimer_bond_k,
                x0: self.dimer_bond_r0,
            }),
        );

        // Angle potentials along the backbone
        for triple in seq.windows(3) {
            let (a, b, c) = (triple[0].name(), triple[1].name(), triple[2].name());
            system.set_angle_potential(
                (a, b, c),
                Box::new(Harmonic {
                    k: self.angle_k,
                    x0: self.angle_theta0,
                }),
            );
        }

        // Non-bonded: WCA-like repulsive LJ between all SOD bead pairs
        // σ = (r_i + r_j), ε from model parameters
        for (i, bead_i) in seq.iter().enumerate() {
            for bead_j in &seq[i..] {
                let sigma = bead_i.radius() + bead_j.radius();
                let pair = PairInteraction::new(
                    Box::new(LennardJones {
                        sigma,
                        epsilon: self.nb_epsilon,
                    }),
                    self.nb_cutoff,
                );
                system.set_pair_potential((bead_i.name(), bead_j.name()), pair);
            }
        }

        info!("Registered EC-SOD CG force field");
    }
}

// ─────────────────────────────── damage state ─────────────────────────────

/// Damage classification for an EC-SOD molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DamageState {
    /// Fully functional — all active sites intact.
    Intact,
    /// Partially damaged — some active sites lost.
    PartiallyDamaged,
    /// Fully inactivated — no catalytic activity.
    Inactivated,
    /// Structurally disrupted — protein unfolded.
    Denatured,
}

impl DamageState {
    /// Whether the molecule retains any catalytic activity.
    pub fn is_active(&self) -> bool {
        matches!(self, DamageState::Intact | DamageState::PartiallyDamaged)
    }
}

impl std::fmt::Display for DamageState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DamageState::Intact => write!(f, "Intact"),
            DamageState::PartiallyDamaged => write!(f, "Partially Damaged"),
            DamageState::Inactivated => write!(f, "Inactivated"),
            DamageState::Denatured => write!(f, "Denatured"),
        }
    }
}

// ─────────────────────────────── instance ─────────────────────────────────

/// A single EC-SOD molecule placed in the simulation system.
///
/// Tracks the structural integrity of active sites and provides catalytic
/// capacity metrics used by the radical scavenging system.
pub struct EcSODInstance {
    /// Index of the first atom in the system.
    first_atom_index: usize,
    /// Total number of CG beads.
    n_beads: usize,
    /// Number of monomers (1 for monomer, 4 for tetramer).
    n_monomers: usize,
    /// System indices of the CuZn active-site beads.
    active_site_indices: Vec<usize>,
    /// Current damage classification.
    damage_state: DamageState,
    /// Fraction of active sites still functional [0, 1].
    catalytic_fraction: f64,
}

impl EcSODInstance {
    /// System atom index of the first bead.
    pub fn first_atom(&self) -> usize {
        self.first_atom_index
    }

    /// System atom index one past the last bead.
    pub fn last_atom_exclusive(&self) -> usize {
        self.first_atom_index + self.n_beads
    }

    /// Number of monomers in this assembly.
    pub fn n_monomers(&self) -> usize {
        self.n_monomers
    }

    /// Current damage state.
    pub fn damage_state(&self) -> DamageState {
        self.damage_state
    }

    /// Fraction of active sites still catalytically competent.
    pub fn catalytic_fraction(&self) -> f64 {
        self.catalytic_fraction
    }

    /// Indices of active-site beads in the system.
    pub fn active_site_indices(&self) -> &[usize] {
        &self.active_site_indices
    }

    /// Center of mass of this SOD molecule in the system.
    pub fn center_of_mass(&self, system: &System) -> Vector3D {
        let particles = system.particles();
        let mut com = Vector3D::zero();
        let mut total_mass = 0.0;
        for i in self.first_atom_index..self.last_atom_exclusive() {
            let m = particles.mass[i];
            com += m * particles.position[i];
            total_mass += m;
        }
        if total_mass > 1e-20 {
            com / total_mass
        } else {
            com
        }
    }

    /// Assess radiation damage to this SOD molecule.
    ///
    /// Checks each active-site bead's displacement from its reference
    /// position. If a bead has been displaced beyond `damage_threshold`
    /// Angstroms (indicating the active-site coordination geometry is
    /// disrupted), that site is marked as inactivated.
    ///
    /// Also checks for overall structural integrity by measuring the
    /// end-to-end distance versus the expected backbone length.
    pub fn assess_damage(
        &mut self,
        system: &System,
        reference_positions: &[Vector3D],
        damage_threshold: f64,
    ) {
        let mut active_count = 0;
        let total_sites = self.active_site_indices.len();

        for &site_idx in &self.active_site_indices {
            if site_idx >= system.size() || site_idx >= reference_positions.len() {
                continue;
            }
            let mut d = system.particles().position[site_idx] - reference_positions[site_idx];
            system.cell.vector_image(&mut d);
            let displacement = d.norm();

            if displacement < damage_threshold {
                active_count += 1;
            }
        }

        self.catalytic_fraction = if total_sites > 0 {
            active_count as f64 / total_sites as f64
        } else {
            0.0
        };

        self.damage_state = if active_count == total_sites {
            DamageState::Intact
        } else if active_count > 0 {
            DamageState::PartiallyDamaged
        } else {
            DamageState::Inactivated
        };

        // Check for denaturation (extreme structural disruption)
        let first = self.first_atom_index;
        let last = self.last_atom_exclusive().saturating_sub(1);
        if first < system.size() && last < system.size() {
            let mut d = system.particles().position[last] - system.particles().position[first];
            system.cell.vector_image(&mut d);
            let end_to_end = d.norm();
            let expected = (self.n_beads as f64 - 1.0) * 20.0; // rough expected length
            if end_to_end > expected * 3.0 {
                self.damage_state = DamageState::Denatured;
                self.catalytic_fraction = 0.0;
            }
        }
    }

    /// Directly inactivate a fraction of active sites (e.g. from radical attack).
    ///
    /// `fraction` is the fraction of *remaining* active sites to knock out.
    pub fn apply_radical_damage(&mut self, fraction: f64) {
        let fraction = fraction.clamp(0.0, 1.0);
        self.catalytic_fraction *= 1.0 - fraction;
        self.damage_state = if self.catalytic_fraction > 0.99 {
            DamageState::Intact
        } else if self.catalytic_fraction > 0.01 {
            DamageState::PartiallyDamaged
        } else {
            DamageState::Inactivated
        };
    }
}

impl std::fmt::Display for EcSODInstance {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "EC-SOD[atoms {}-{}, {}mer, {}, {:.0}% active]",
            self.first_atom_index,
            self.last_atom_exclusive() - 1,
            self.n_monomers,
            self.damage_state,
            self.catalytic_fraction * 100.0,
        )
    }
}

// ─────────────────────────────── population ───────────────────────────────

/// Collection of EC-SOD molecules in the simulation system.
///
/// Provides spatially-resolved protection metrics: at each point in space,
/// the local SOD concentration determines the superoxide scavenging rate.
///
/// # Example
///
/// ```ignore
/// use gumol_sim::radiation::ecsod::{EcSODModel, EcSODPopulation};
///
/// let model = EcSODModel::new();
/// let mut pop = EcSODPopulation::new(model);
///
/// // Add 4 tetramers scattered in the box
/// for &pos in &[[50.0,50.0,50.0], [150.0,50.0,50.0], [50.0,150.0,50.0], [150.0,150.0,50.0]] {
///     pop.add_tetramer(&mut system, pos);
/// }
///
/// // After radiation event: assess damage
/// pop.assess_all_damage(&system, &reference, 5.0);
///
/// // Get local SOD concentration at a radical's position
/// let conc = pop.local_sod_concentration(&system, &position);
/// ```
pub struct EcSODPopulation {
    /// The CG model used for all molecules in this population.
    model: EcSODModel,
    /// All EC-SOD instances.
    instances: Vec<EcSODInstance>,
    /// Reference positions for damage assessment (captured at setup).
    reference_positions: Vec<Vector3D>,
    /// Damage threshold (Å) for active-site inactivation.
    damage_threshold: f64,
}

impl EcSODPopulation {
    /// Create an empty population with the given model.
    pub fn new(model: EcSODModel) -> EcSODPopulation {
        EcSODPopulation {
            model,
            instances: Vec::new(),
            reference_positions: Vec::new(),
            damage_threshold: 5.0,
        }
    }

    /// Set the damage threshold (Å).
    ///
    /// Active-site beads displaced more than this from their reference
    /// position are considered inactivated. Default: 5.0 Å.
    pub fn set_damage_threshold(&mut self, threshold: f64) {
        assert!(threshold > 0.0);
        self.damage_threshold = threshold;
    }

    /// Add a monomer to the system. Returns its index in the population.
    pub fn add_monomer(&mut self, system: &mut System, center: [f64; 3]) -> usize {
        let instance = self.model.add_monomer(system, center);
        let idx = self.instances.len();
        self.instances.push(instance);
        idx
    }

    /// Add a tetramer to the system. Returns its index in the population.
    pub fn add_tetramer(&mut self, system: &mut System, center: [f64; 3]) -> usize {
        let instance = self.model.add_tetramer(system, center);
        let idx = self.instances.len();
        self.instances.push(instance);
        idx
    }

    /// Register CG force field potentials with the system.
    ///
    /// Call once after adding all molecules.
    pub fn register_potentials(&self, system: &mut System) {
        self.model.register_potentials(system);
    }

    /// Capture current positions as the undamaged reference.
    ///
    /// Call after equilibration, before radiation exposure.
    pub fn capture_reference(&mut self, system: &System) {
        self.reference_positions = system.particles().position.to_vec();
    }

    /// Number of EC-SOD molecules in the population.
    pub fn len(&self) -> usize {
        self.instances.len()
    }

    /// Whether the population is empty.
    pub fn is_empty(&self) -> bool {
        self.instances.is_empty()
    }

    /// Access a specific instance.
    pub fn instance(&self, index: usize) -> &EcSODInstance {
        &self.instances[index]
    }

    /// Mutable access to a specific instance.
    pub fn instance_mut(&mut self, index: usize) -> &mut EcSODInstance {
        &mut self.instances[index]
    }

    /// Iterate over all instances.
    pub fn iter(&self) -> std::slice::Iter<'_, EcSODInstance> {
        self.instances.iter()
    }

    /// Total number of active sites across all molecules.
    pub fn total_active_sites(&self) -> usize {
        self.instances.iter().map(|inst| inst.active_site_indices.len()).sum()
    }

    /// Number of intact (undamaged) molecules.
    pub fn intact_count(&self) -> usize {
        self.instances
            .iter()
            .filter(|i| i.damage_state == DamageState::Intact)
            .count()
    }

    /// Fraction of total catalytic capacity remaining.
    pub fn overall_catalytic_fraction(&self) -> f64 {
        if self.instances.is_empty() {
            return 0.0;
        }
        let total: f64 = self.instances.iter().map(|i| i.catalytic_fraction).sum();
        total / self.instances.len() as f64
    }

    /// Assess radiation damage on all EC-SOD molecules.
    ///
    /// Uses the reference positions captured by [`capture_reference`]
    /// to determine active-site displacements.
    pub fn assess_all_damage(&mut self, system: &System) {
        if self.reference_positions.is_empty() {
            return;
        }
        let threshold = self.damage_threshold;
        let ref_pos = &self.reference_positions;
        for instance in &mut self.instances {
            instance.assess_damage(system, ref_pos, threshold);
        }
    }

    /// Assess radical-induced damage on SOD molecules.
    ///
    /// For each SOD instance, counts oxidant radicals (•OH, O₂⁻•) within
    /// the scavenging radius of any active-site bead. High local oxidant
    /// concentration can inactivate the enzyme.
    ///
    /// `damage_rate` is the probability of inactivation per oxidant radical
    /// per SOD molecule per call. Typical: 1e-4 to 1e-2.
    pub fn assess_radical_damage(
        &mut self,
        system: &System,
        radicals: &RadicalInventory,
        damage_rate: f64,
    ) {
        let radius = self.model.scavenging_radius;

        for instance in &mut self.instances {
            if !instance.damage_state.is_active() {
                continue;
            }

            let mut oxidant_count = 0.0;
            for &site_idx in &instance.active_site_indices {
                if site_idx >= system.size() {
                    continue;
                }
                let site_pos = system.particles().position[site_idx];
                let nearby = radicals.within_radius(&site_pos, radius);
                for rad in nearby {
                    if rad.species.is_oxidant() {
                        oxidant_count += rad.count;
                    }
                }
            }

            if oxidant_count > 0.0 {
                let damage_fraction = (damage_rate * oxidant_count).min(1.0);
                instance.apply_radical_damage(damage_fraction);
            }
        }
    }

    /// Local SOD concentration (mol/L) at a given position.
    ///
    /// Computes the effective concentration from all active SOD molecules
    /// within the scavenging radius, weighted by their catalytic fraction
    /// and distance.
    ///
    /// This value can be passed to [`RadicalKinetics::with_sod`](super::RadicalKinetics::with_sod)
    /// for spatially-resolved radical scavenging.
    pub fn local_sod_concentration(
        &self,
        system: &System,
        position: &Vector3D,
    ) -> f64 {
        if self.instances.is_empty() {
            return 0.0;
        }

        let radius = self.model.scavenging_radius;
        let r2_max = radius * radius;
        let mut weighted_count = 0.0;

        for instance in &self.instances {
            if !instance.damage_state.is_active() {
                continue;
            }

            // Use closest active site as representative position
            let mut min_r2 = f64::MAX;
            for &site_idx in &instance.active_site_indices {
                if site_idx >= system.size() {
                    continue;
                }
                let mut d = system.particles().position[site_idx] - *position;
                system.cell.vector_image(&mut d);
                min_r2 = min_r2.min(d.norm2());
            }

            if min_r2 < r2_max {
                let r = min_r2.sqrt();
                let distance_weight = 1.0 - r / radius;
                weighted_count += instance.catalytic_fraction * distance_weight;
            }
        }

        // Convert count to molar concentration
        // Effective local volume = 4/3 π r³ (in ų)
        // 1 Å³ = 1e-27 L, N_A = 6.022e23
        let volume_angstrom3 = (4.0 / 3.0) * std::f64::consts::PI * radius.powi(3);
        let volume_liters = volume_angstrom3 * 1e-27;

        if volume_liters < 1e-50 {
            return 0.0;
        }

        weighted_count / (6.022e23 * volume_liters)
    }

    /// Bulk SOD concentration (mol/L) in the simulation box.
    ///
    /// Based on total number of active molecules and the cell volume.
    pub fn bulk_concentration(&self, system: &System) -> f64 {
        let active_mols: f64 = self
            .instances
            .iter()
            .map(|i| i.catalytic_fraction)
            .sum();

        let volume_angstrom3 = system.cell.volume();
        if volume_angstrom3 < 1e-10 {
            return 0.0;
        }

        let volume_liters = volume_angstrom3 * 1e-27;
        active_mols / (6.022e23 * volume_liters)
    }

    /// Generate a protection report for the current state.
    pub fn protection_report(&self, system: &System) -> ProtectionReport {
        let total = self.instances.len();
        let intact = self.intact_count();
        let partially_damaged = self
            .instances
            .iter()
            .filter(|i| i.damage_state == DamageState::PartiallyDamaged)
            .count();
        let inactivated = self
            .instances
            .iter()
            .filter(|i| i.damage_state == DamageState::Inactivated)
            .count();
        let denatured = self
            .instances
            .iter()
            .filter(|i| i.damage_state == DamageState::Denatured)
            .count();

        ProtectionReport {
            total_molecules: total,
            intact,
            partially_damaged,
            inactivated,
            denatured,
            overall_catalytic_fraction: self.overall_catalytic_fraction(),
            bulk_concentration_mol_per_l: self.bulk_concentration(system),
        }
    }
}

impl std::fmt::Display for EcSODPopulation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== EC-SOD Population ===")?;
        writeln!(f, "Molecules:    {}", self.instances.len())?;
        writeln!(f, "Intact:       {}", self.intact_count())?;
        writeln!(
            f,
            "Catalytic:    {:.1}%",
            self.overall_catalytic_fraction() * 100.0
        )?;
        for (i, inst) in self.instances.iter().enumerate() {
            writeln!(f, "  [{}] {}", i, inst)?;
        }
        Ok(())
    }
}

// ─────────────────────────── protection report ────────────────────────────

/// Summary of EC-SOD protection status.
#[derive(Debug, Clone)]
pub struct ProtectionReport {
    /// Total EC-SOD molecules.
    pub total_molecules: usize,
    /// Fully intact molecules.
    pub intact: usize,
    /// Partially damaged (some active sites lost).
    pub partially_damaged: usize,
    /// Fully inactivated (no catalytic activity).
    pub inactivated: usize,
    /// Structurally denatured.
    pub denatured: usize,
    /// Overall catalytic fraction [0, 1].
    pub overall_catalytic_fraction: f64,
    /// Bulk SOD concentration in the simulation box (mol/L).
    pub bulk_concentration_mol_per_l: f64,
}

impl ProtectionReport {
    /// Whether a majority of SOD is still functional.
    pub fn is_protective(&self) -> bool {
        self.overall_catalytic_fraction > 0.5
    }

    /// Dose Reduction Factor (DRF) estimate.
    ///
    /// Based on the surviving catalytic capacity, estimates how much the
    /// effective radiation dose is reduced by SOD protection.
    ///
    /// DRF = 1 / (1 + k₂ × [SOD] × τ_base)
    ///
    /// where k₂ is the SOD second-order rate constant and τ_base is the
    /// baseline superoxide lifetime.
    pub fn dose_reduction_factor(&self) -> f64 {
        let k2 = 2.0e9; // M⁻¹s⁻¹ (diffusion-limited)
        let tau_base = 1e-3; // baseline superoxide lifetime (s)
        let effective_conc = self.bulk_concentration_mol_per_l * self.overall_catalytic_fraction;
        1.0 / (1.0 + k2 * effective_conc * tau_base)
    }
}

impl std::fmt::Display for ProtectionReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== EC-SOD Protection Report ===")?;
        writeln!(f, "Total molecules:     {}", self.total_molecules)?;
        writeln!(f, "  Intact:            {}", self.intact)?;
        writeln!(f, "  Partially damaged: {}", self.partially_damaged)?;
        writeln!(f, "  Inactivated:       {}", self.inactivated)?;
        writeln!(f, "  Denatured:         {}", self.denatured)?;
        writeln!(
            f,
            "Catalytic capacity:  {:.1}%",
            self.overall_catalytic_fraction * 100.0
        )?;
        writeln!(
            f,
            "Bulk [SOD]:          {:.2e} mol/L",
            self.bulk_concentration_mol_per_l
        )?;
        writeln!(
            f,
            "Dose Reduction:      {:.4}",
            self.dose_reduction_factor()
        )?;
        writeln!(
            f,
            "Protective:          {}",
            if self.is_protective() { "YES" } else { "NO" }
        )?;
        Ok(())
    }
}

#[cfg(test)]
#[allow(unused_results)]
mod tests {
    use super::*;
    use gumol_core::UnitCell;

    fn test_system() -> System {
        System::with_cell(UnitCell::cubic(300.0))
    }

    #[test]
    fn bead_type_properties() {
        let seq = SODBeadType::monomer_sequence();
        assert_eq!(seq.len(), BEADS_PER_MONOMER);
        assert!(seq[ACTIVE_SITE_INDEX].is_active_site());

        for bead in seq {
            assert!(bead.mass_amu() > 0.0);
            assert!(bead.radius() > 0.0);
            assert!(!bead.name().is_empty());
        }
    }

    #[test]
    fn bead_type_display() {
        assert_eq!(format!("{}", SODBeadType::CuZn), "CUZN");
        assert_eq!(format!("{}", SODBeadType::HBD), "HBD");
    }

    #[test]
    fn build_monomer() {
        let model = EcSODModel::new();
        let mol = model.build_monomer();
        assert_eq!(mol.size(), BEADS_PER_MONOMER);
    }

    #[test]
    fn add_monomer_to_system() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let instance = model.add_monomer(&mut system, [150.0, 150.0, 150.0]);

        assert_eq!(system.size(), BEADS_PER_MONOMER);
        assert_eq!(instance.n_monomers(), 1);
        assert_eq!(instance.active_site_indices().len(), 1);
        assert_eq!(instance.damage_state(), DamageState::Intact);
        assert_eq!(instance.catalytic_fraction(), 1.0);
    }

    #[test]
    fn add_tetramer_to_system() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let instance = model.add_tetramer(&mut system, [150.0, 150.0, 150.0]);

        assert_eq!(system.size(), 4 * BEADS_PER_MONOMER);
        assert_eq!(instance.n_monomers(), 4);
        assert_eq!(instance.active_site_indices().len(), 4);
    }

    #[test]
    fn register_potentials_no_panic() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let _ = model.add_monomer(&mut system, [150.0, 150.0, 150.0]);
        model.register_potentials(&mut system);
    }

    #[test]
    fn center_of_mass() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let instance = model.add_monomer(&mut system, [150.0, 150.0, 150.0]);
        let com = instance.center_of_mass(&system);

        // COM should be near the center we specified
        assert!((com[1] - 150.0).abs() < 1.0);
        assert!((com[2] - 150.0).abs() < 1.0);
    }

    #[test]
    fn damage_state_properties() {
        assert!(DamageState::Intact.is_active());
        assert!(DamageState::PartiallyDamaged.is_active());
        assert!(!DamageState::Inactivated.is_active());
        assert!(!DamageState::Denatured.is_active());
    }

    #[test]
    fn apply_radical_damage() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut instance = model.add_monomer(&mut system, [150.0, 150.0, 150.0]);

        instance.apply_radical_damage(0.3);
        assert!(instance.catalytic_fraction() < 0.75);
        assert_eq!(instance.damage_state(), DamageState::PartiallyDamaged);

        instance.apply_radical_damage(1.0);
        assert!(instance.catalytic_fraction() < 0.01);
        assert_eq!(instance.damage_state(), DamageState::Inactivated);
    }

    #[test]
    fn assess_damage_no_displacement() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut instance = model.add_monomer(&mut system, [150.0, 150.0, 150.0]);

        let reference = system.particles().position.to_vec();
        instance.assess_damage(&system, &reference, 5.0);

        assert_eq!(instance.damage_state(), DamageState::Intact);
        assert_eq!(instance.catalytic_fraction(), 1.0);
    }

    #[test]
    fn assess_damage_with_displacement() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut instance = model.add_monomer(&mut system, [150.0, 150.0, 150.0]);

        let reference = system.particles().position.to_vec();

        // Displace the active-site bead far away
        let cuzn_idx = instance.active_site_indices()[0];
        system.particles_mut().position[cuzn_idx] = Vector3D::new(200.0, 200.0, 200.0);

        instance.assess_damage(&system, &reference, 5.0);

        assert_eq!(instance.damage_state(), DamageState::Inactivated);
        assert!(instance.catalytic_fraction() < 0.01);
    }

    #[test]
    fn population_basics() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        assert!(pop.is_empty());

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);
        assert_eq!(pop.len(), 1);
        assert_eq!(pop.intact_count(), 1);
        assert_eq!(pop.overall_catalytic_fraction(), 1.0);
    }

    #[test]
    fn population_multiple_tetramers() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [75.0, 150.0, 150.0]);
        pop.add_tetramer(&mut system, [225.0, 150.0, 150.0]);

        assert_eq!(pop.len(), 2);
        assert_eq!(system.size(), 8 * BEADS_PER_MONOMER);
    }

    #[test]
    fn local_concentration() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_monomer(&mut system, [150.0, 150.0, 150.0]);

        let near = pop.local_sod_concentration(&system, &Vector3D::new(150.0, 150.0, 150.0));
        let far = pop.local_sod_concentration(&system, &Vector3D::new(0.0, 0.0, 0.0));

        assert!(near > far, "Near SOD should have higher concentration");
    }

    #[test]
    fn bulk_concentration_positive() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);
        let conc = pop.bulk_concentration(&system);

        assert!(conc > 0.0);
    }

    #[test]
    fn protection_report() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);

        let report = pop.protection_report(&system);
        assert_eq!(report.total_molecules, 1);
        assert_eq!(report.intact, 1);
        assert!(report.is_protective());
        assert!(report.dose_reduction_factor() <= 1.0);
        assert!(report.dose_reduction_factor() > 0.0);
    }

    #[test]
    fn protection_report_display() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);

        let report = pop.protection_report(&system);
        let s = format!("{}", report);
        assert!(s.contains("EC-SOD Protection Report"));
        assert!(s.contains("Dose Reduction"));
    }

    #[test]
    fn instance_display() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let instance = model.add_tetramer(&mut system, [150.0, 150.0, 150.0]);
        let s = format!("{}", instance);
        assert!(s.contains("EC-SOD"));
        assert!(s.contains("4mer"));
        assert!(s.contains("Intact"));
    }

    #[test]
    fn population_display() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);

        let s = format!("{}", pop);
        assert!(s.contains("EC-SOD Population"));
        assert!(s.contains("Intact"));
    }

    #[test]
    fn population_assess_damage() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);
        pop.capture_reference(&system);

        // No displacement → all intact
        pop.assess_all_damage(&system);
        assert_eq!(pop.intact_count(), 1);
        assert_eq!(pop.overall_catalytic_fraction(), 1.0);
    }

    #[test]
    fn dose_reduction_factor() {
        let report = ProtectionReport {
            total_molecules: 1,
            intact: 1,
            partially_damaged: 0,
            inactivated: 0,
            denatured: 0,
            overall_catalytic_fraction: 1.0,
            bulk_concentration_mol_per_l: 1.0e-6, // 1 µM
        };

        let drf = report.dose_reduction_factor();
        // k2 * [SOD] * tau = 2e9 * 1e-6 * 1e-3 = 2.0
        // DRF = 1/(1+2) = 0.333
        assert!((drf - 1.0 / 3.0).abs() < 0.01);
    }

    #[test]
    fn damaged_population_loses_protection() {
        let mut system = test_system();
        let model = EcSODModel::new();
        let mut pop = EcSODPopulation::new(model);

        pop.add_tetramer(&mut system, [150.0, 150.0, 150.0]);

        let before = pop.protection_report(&system);

        // Damage the SOD
        pop.instance_mut(0).apply_radical_damage(0.8);

        let after = pop.protection_report(&system);

        assert!(after.overall_catalytic_fraction < before.overall_catalytic_fraction);
        assert!(after.dose_reduction_factor() > before.dose_reduction_factor());
    }
}
