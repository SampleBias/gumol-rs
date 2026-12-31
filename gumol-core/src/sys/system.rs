// Gumol, an extensible molecular simulation engine
// Copyright (C) 2015-2016 Gumol's contributors — BSD license

use std::cmp::{max, min};
use std::ops::{Deref, DerefMut};
use std::sync::atomic::{AtomicU64, Ordering};

static NEXT_PAIR_REVISION: AtomicU64 = AtomicU64::new(1);
static NEXT_COULOMB_REVISION: AtomicU64 = AtomicU64::new(1);
static NEXT_BONDED_REVISION: AtomicU64 = AtomicU64::new(1);

use log_once::warn_once;
use soa_derive::soa_zip;

use super::atom_label::AtomLabel;
use super::interactions::ExplicitDihedral;
use crate::energy::{CmapGrid, CmapTerm};
use crate::sys::NeighborList;
use crate::Dihedral;
use crate::{AnglePotential, BondPath, BondPotential, DihedralPotential, PairInteraction};
use crate::{Composition, EnergyEvaluator, ForceError, ForceProvider, Interactions};
use crate::{Configuration, Molecule, UnitCell};
use crate::{CoulombicPotential, GlobalPotential};
use crate::{Matrix3, Vector3D};

/// The number of degrees of freedom simulated in a given system
#[derive(Clone, PartialEq, Debug)]
pub enum DegreesOfFreedom {
    /// All particles are explicitly simulated
    Particles,
    /// All molecules are simulated as rigid bodies
    Molecules,
    /// All particles are explicitly simulated, but some degrees of freedom
    /// are frozen. The usize value is the number of frozen degree of freedom.
    Frozen(usize),
}

/// The `System` type hold all the data about a simulated system.
///
/// This data contains:
///
///   - an unit cell, containing the system;
///   - a list of particles in the system;
///   - a list of molecules in the system;
///   - a list of interactions, associating particles kinds and potentials
///
/// In the implementation, the particles contained in a molecule are guaranteed
/// to be contiguous in memory. This allow for faster access when iterating
/// over molecules, and easier molecule removal from the system.
#[derive(Clone)]
pub struct System {
    /// The system configuration
    configuration: Configuration,
    /// All the interactions in this system
    interactions: Interactions,
    pair_revision: u64,
    coulomb_revision: u64,
    bonded_revision: u64,
    /// Externally managed temperature for the system
    external_temperature: Option<f64>,
    /// Number of degrees of freedom simulated in the system. This default to
    /// `DegreesOfFreedom::Particles`, and is set in the simulation setup.
    pub simulated_degrees_of_freedom: DegreesOfFreedom,
    /// The current simulation step
    pub step: u64,
    /// Physical time of this state, in fs, when the time origin is known.
    simulation_time_fs: Option<f64>,
    /// Optional force provider (e.g. GPU accelerator). When set, forces() uses it.
    force_provider: Option<std::sync::Arc<dyn ForceProvider>>,
    /// Optional neighbor list for efficient force computation
    neighbor_list: Option<NeighborList>,
    /// Maximum allowed force magnitude for force capping.
    /// Forces exceeding this will be scaled down. If None, force capping is disabled.
    /// This is critical for radiation damage simulations to prevent numerical instability.
    force_capping: Option<f64>,
    /// Chemical names parallel to the particles. Empty, or one entry per atom.
    atom_labels: Vec<AtomLabel>,
    /// CMAP grids referenced by [`System::cmap_terms`].
    cmap_grids: Vec<CmapGrid>,
    /// Backbone (φ, ψ) corrections. Empty unless a caller registered them.
    cmap_terms: Vec<CmapTerm>,
}

impl System {
    /// Create a new empty `System`
    pub fn new() -> System {
        System::with_configuration(Configuration::new())
    }

    /// Create an empty system with a specific unit cell
    pub fn with_cell(cell: UnitCell) -> System {
        let mut configuration = Configuration::new();
        configuration.cell = cell;
        System::with_configuration(configuration)
    }

    /// Create a system with the specified `configuration`, and no interactions.
    fn with_configuration(configuration: Configuration) -> System {
        System {
            configuration,
            interactions: Interactions::new(),
            pair_revision: NEXT_PAIR_REVISION.fetch_add(1, Ordering::Relaxed),
            coulomb_revision: NEXT_COULOMB_REVISION.fetch_add(1, Ordering::Relaxed),
            bonded_revision: NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed),
            step: 0,
            simulation_time_fs: None,
            external_temperature: None,
            simulated_degrees_of_freedom: DegreesOfFreedom::Particles,
            force_provider: None,
            neighbor_list: None,
            force_capping: None,
            atom_labels: Vec::new(),
            cmap_grids: Vec::new(),
            cmap_terms: Vec::new(),
        }
    }

    /// Physical time in fs, or `None` if the time origin is unknown.
    pub fn simulation_time_fs(&self) -> Option<f64> {
        self.simulation_time_fs
    }

    /// Set the known physical time in fs, or clear an unknown time origin.
    pub fn set_simulation_time_fs(&mut self, time: Option<f64>) {
        assert!(
            time.is_none_or(|value| value.is_finite() && value >= 0.0),
            "simulation time must be finite and non-negative"
        );
        self.simulation_time_fs = time;
    }

    /// Store `grid` and return the id a [`CmapTerm`] uses.
    pub fn add_cmap_grid(&mut self, grid: CmapGrid) -> usize {
        self.cmap_grids.push(grid);
        self.cmap_grids.len() - 1
    }

    /// Register one backbone correction. `term.grid` must come from [`System::add_cmap_grid`].
    pub fn add_cmap_term(&mut self, term: CmapTerm) {
        assert!(term.grid < self.cmap_grids.len(), "CMAP term references a missing grid");
        self.cmap_terms.push(term);
    }

    /// Registered CMAP corrections, in insertion order.
    pub fn cmap_terms(&self) -> &[CmapTerm] {
        &self.cmap_terms
    }

    /// Grids stored on this system.
    pub fn cmap_grids(&self) -> &[CmapGrid] {
        &self.cmap_grids
    }

    /// Grid `id` previously returned by [`System::add_cmap_grid`].
    pub fn cmap_grid(&self, id: usize) -> &CmapGrid {
        &self.cmap_grids[id]
    }

    /// Replace the chemical labels. `labels` must contain one entry per atom.
    ///
    /// Particle names are left unchanged, so potential lookup is unaffected.
    pub fn set_atom_labels(&mut self, labels: Vec<AtomLabel>) {
        assert!(
            labels.len() == self.size(),
            "atom labels cover {} atoms but the system has {}",
            labels.len(),
            self.size()
        );
        self.atom_labels = labels;
        self.configuration.bump_topology_revision();
    }

    /// Chemical labels, or an empty slice when this system has none.
    pub fn atom_labels(&self) -> &[AtomLabel] {
        &self.atom_labels
    }

    /// Set the force provider for GPU or other acceleration.
    /// When set, [`System::forces`] will use this provider.
    pub fn set_force_provider(&mut self, provider: std::sync::Arc<dyn ForceProvider>) {
        self.force_provider = Some(provider);
    }

    /// Clear the force provider, reverting to default CPU computation.
    pub fn clear_force_provider(&mut self) {
        self.force_provider = None;
    }

    /// Borrow the active force provider, if one is attached.
    pub fn force_provider(&self) -> Option<&std::sync::Arc<dyn ForceProvider>> {
        self.force_provider.as_ref()
    }

    /// Set the maximum allowed force magnitude for force capping.
    ///
    /// Forces exceeding this magnitude will be scaled down proportionally,
    /// preserving the force direction. This is critical for radiation damage
    /// simulations to prevent numerical instability when high-energy particles
    /// generate extremely large forces.
    ///
    /// # Arguments
    ///
    /// * `max_force` - Maximum allowed force magnitude (in simulation units).
    ///   Use None to disable force capping (default).
    ///
    /// # Examples
    ///
    /// ```
    /// # use gumol_core::System;
    /// let mut system = System::new();
    /// // Enable force capping at 1000.0 kJ/mol/nm
    /// system.set_force_capping(Some(1000.0));
    /// // Disable force capping
    /// system.set_force_capping(None);
    /// ```
    pub fn set_force_capping(&mut self, max_force: Option<f64>) {
        if let Some(force) = max_force {
            assert!(force > 0.0, "Force capping limit must be positive");
            log::info!("Force capping enabled with maximum force: {force}");
        } else {
            log::info!("Force capping disabled");
        }
        self.force_capping = max_force;
    }

    /// Get the current force capping limit.
    ///
    /// Returns None if force capping is disabled (default).
    pub fn get_force_capping(&self) -> Option<f64> {
        self.force_capping
    }

    /// Disable force capping.
    ///
    /// This is equivalent to calling `set_force_capping(None)`.
    pub fn disable_force_capping(&mut self) {
        log::info!("Force capping disabled");
        self.force_capping = None;
    }

    /// Get the force capping configuration.
    ///
    /// This is used internally by force computation to check if capping is enabled.
    /// Returns (enabled, max_force) tuple.
    #[doc(hidden)]
    pub fn force_capping_config(&self) -> (bool, f64) {
        (self.force_capping.is_some(), self.force_capping.unwrap_or(f64::MAX))
    }

    /// Set the neighbor list for efficient force computation.
    /// When set, [`System::forces`] will use this neighbor list instead of
    /// the O(N²) naive pair iteration.
    pub fn set_neighbor_list(&mut self, neighbor_list: NeighborList) {
        self.neighbor_list = Some(neighbor_list);
    }

    /// Get a mutable reference to the neighbor list if it exists
    pub fn neighbor_list_mut(&mut self) -> Option<&mut NeighborList> {
        self.neighbor_list.as_mut()
    }

    /// Get a reference to the neighbor list if it exists
    pub fn neighbor_list(&self) -> Option<&NeighborList> {
        self.neighbor_list.as_ref()
    }

    /// Clear the neighbor list, reverting to default O(N²) pair iteration.
    pub fn clear_neighbor_list(&mut self) {
        self.neighbor_list = None;
    }

    /// Update the neighbor list if it exists and needs updating.
    /// This should be called before force computation if using neighbor lists.
    pub fn update_neighbor_list(&mut self) {
        let _timer = crate::profiling::span("neighbor_list_update");
        let gpu_managed =
            self.force_provider.as_ref().is_some_and(|p| p.manages_own_neighbor_list());
        // Take the neighbor list temporarily to avoid borrow conflicts
        if let Some(mut neighbor_list) = self.neighbor_list.take() {
            if let Some(cutoff) = self.maximum_cutoff() {
                if !cutoff.is_finite() || cutoff <= 0.0 {
                    // A finite list cannot represent an unbounded interaction.
                    // Leave it disabled so force and energy use direct pairs.
                    return;
                }
                if cutoff > neighbor_list.cutoff() {
                    neighbor_list.set_cutoff(cutoff);
                }
            }
            if gpu_managed {
                neighbor_list.mark_host_stale();
            } else {
                neighbor_list.update(self);
            }
            self.neighbor_list = Some(neighbor_list);
        }
    }

    /// Ensure the host CPU neighbor list is freshly built when enabled, even if
    /// the active force provider manages its own device-side neighbor list.
    pub fn ensure_host_neighbor_list(&mut self) {
        if self.neighbor_list.as_ref().is_some_and(NeighborList::is_host_stale) {
            if let Some(mut neighbor_list) = self.neighbor_list.take() {
                if let Some(cutoff) = self.maximum_cutoff() {
                    if !cutoff.is_finite() || cutoff <= 0.0 {
                        return;
                    }
                    if cutoff > neighbor_list.cutoff() {
                        neighbor_list.set_cutoff(cutoff);
                    }
                }
                neighbor_list.update(self);
                self.neighbor_list = Some(neighbor_list);
            }
        }
    }

    /// Borrow a valid host neighbor list if neighbor lists are enabled.
    ///
    /// When a GPU force provider deferred host rebuilds (`is_host_stale()`),
    /// this constructs a fresh host list on demand so CPU energy/virial/fallback
    /// paths never read stale pairs or fall back to O(N²).
    pub(crate) fn with_host_neighbor_list<R>(
        &self,
        f: impl FnOnce(Option<&NeighborList>) -> R,
    ) -> R {
        match self.neighbor_list.as_ref() {
            None => f(None),
            Some(nl) if !nl.is_host_stale() => f(Some(nl)),
            Some(nl) => {
                let cutoff = self
                    .maximum_cutoff()
                    .filter(|c| c.is_finite() && *c > 0.0)
                    .map_or(nl.cutoff(), |c| c.max(nl.cutoff()));
                let mut fresh =
                    NeighborList::with_options(cutoff, nl.skin(), nl.update_frequency());
                fresh.update(self);
                f(Some(&fresh))
            }
        }
    }

    /// Enable neighbor list with automatic cutoff detection from system potentials.
    /// This will create a neighbor list with cutoff set to the maximum cutoff
    /// from all pair potentials in the system.
    pub fn enable_neighbor_list(&mut self) {
        if let Some(max_cutoff) = self.maximum_cutoff() {
            if !max_cutoff.is_finite() || max_cutoff <= 0.0 {
                self.clear_neighbor_list();
                return;
            }
            let gpu_managed =
                self.force_provider.as_ref().is_some_and(|p| p.manages_own_neighbor_list());
            let mut neighbor_list = NeighborList::new(max_cutoff);
            drop(self.neighbor_list.take());
            if gpu_managed {
                neighbor_list.mark_host_stale();
            } else {
                neighbor_list.update(self);
            }
            self.neighbor_list = Some(neighbor_list);
        }
    }
    /// Add a molecule to the system
    pub fn add_molecule(&mut self, mut molecule: Molecule) {
        for (kind, name) in soa_zip!(molecule.particles_mut(), [mut kind, name]) {
            *kind = self.interactions.get_kind(name);
        }
        self.configuration.add_molecule(molecule);
    }

    /// Get the composition in particles and molecules of the configuration
    pub fn composition(&self) -> Composition {
        let mut composition = Composition::new();
        for &kind in self.particles().kind {
            composition.add_particle(kind);
        }
        for molecule in self.molecules() {
            composition.add_molecule(molecule.hash());
        }
        return composition;
    }

    /// Use an external temperature for all the system properties. Calling this
    /// with `Some(temperature)` will replace all the computation of the
    /// temperature from the velocities with the given values. Calling it with
    /// `None` will use the velocities.
    ///
    /// The default is to use the velocities unless this function is called.
    pub fn simulated_temperature(&mut self, temperature: Option<f64>) {
        if let Some(temperature) = temperature {
            assert!(temperature >= 0.0, "External temperature must be positive");
        }
        self.external_temperature = temperature;
    }

    /// Return the external temperature override, if one is active.
    pub fn simulated_temperature_override(&self) -> Option<f64> {
        self.external_temperature
    }
}

/// Functions related to interactions
impl System {
    /// Get an helper struct to evaluate the energy of this system.
    pub fn energy_evaluator(&self) -> EnergyEvaluator<'_> {
        EnergyEvaluator::new(self)
    }

    /// Set the pair interaction `potential` for atoms with types `i` and `j`
    #[allow(clippy::manual_assert)]
    pub fn set_pair_potential(&mut self, (i, j): (&str, &str), potential: PairInteraction) {
        if self.cell.lengths().iter().any(|&d| 0.5 * d < potential.cutoff()) {
            panic!(
                "Can not add a potential with a cutoff bigger than half of the \
                smallest cell length. Try increasing the cell size or decreasing \
                the cutoff."
            );
        }
        self.interactions.set_pair((i, j), potential);
        self.pair_revision = NEXT_PAIR_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Revision of pair interactions for accelerator cache invalidation.
    /// Clones share a revision until either copy changes a pair potential.
    pub fn pair_revision(&self) -> u64 {
        self.pair_revision
    }

    /// Monotonic revision bumped whenever the Coulomb solver changes.
    pub fn coulomb_revision(&self) -> u64 {
        self.coulomb_revision
    }

    /// Monotonic revision bumped whenever any bond, angle, dihedral, or improper potential changes.
    pub fn bonded_revision(&self) -> u64 {
        self.bonded_revision
    }

    /// Set the bond interaction `potential` for atoms with types `i` and `j`
    pub fn set_bond_potential(&mut self, (i, j): (&str, &str), potential: Box<dyn BondPotential>) {
        self.interactions.set_bond((i, j), potential);
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Set the angle interaction `potential` for atoms with types `i`, `j`, and `k`
    pub fn set_angle_potential(
        &mut self,
        (i, j, k): (&str, &str, &str),
        potential: Box<dyn AnglePotential>,
    ) {
        self.interactions.set_angle((i, j, k), potential);
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Set the dihedral angle interaction `potential` for atoms with types
    /// `i`, `j`, `k`, and `m`.
    pub fn set_dihedral_potential(
        &mut self,
        (i, j, k, m): (&str, &str, &str, &str),
        potential: Box<dyn DihedralPotential>,
    ) {
        self.interactions.set_dihedral((i, j, k, m), potential);
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Set the coulombic interaction for all pairs to `potential`
    #[allow(clippy::manual_assert)]
    pub fn set_coulomb_potential(&mut self, potential: Box<dyn CoulombicPotential>) {
        if let Some(cutoff) = potential.cutoff() {
            if self.cell.lengths().iter().any(|&d| 0.5 * d < cutoff) {
                panic!(
                    "Can not add a potential with a cutoff bigger than half of the \
                    smallest cell length. Try increasing the cell size or decreasing \
                    the cutoff."
                );
            }
        }
        self.interactions.coulomb = Some(potential);
        self.coulomb_revision = NEXT_COULOMB_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Add the `potential` global interaction
    pub fn add_global_potential(&mut self, potential: Box<dyn GlobalPotential>) {
        self.interactions.globals.push(potential);
    }

    /// Get the pair potential acting between the particles at indexes `i` and `j`.
    pub fn pair_potential(&self, i: usize, j: usize) -> Option<&PairInteraction> {
        let kind_i = self.particles().kind[i];
        let kind_j = self.particles().kind[j];
        return self.interactions.pair((kind_i, kind_j));
    }

    /// Get read-only access to the interactions for this system
    pub fn interactions(&self) -> &Interactions {
        &self.interactions
    }

    /// Set the bond potential for atoms `i` and `j`, overriding the atom-type potential.
    pub fn set_indexed_bond_potential(
        &mut self,
        i: usize,
        j: usize,
        potential: Box<dyn BondPotential>,
    ) {
        self.interactions.set_indexed_bond(i, j, potential);
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Set the angle potential for atoms `i`, `j`, and `k`, with `j` central.
    ///
    /// The stored key matches [`Angle::new`](crate::Angle::new).
    pub fn set_indexed_angle_potential(
        &mut self,
        i: usize,
        j: usize,
        k: usize,
        potential: Box<dyn AnglePotential>,
    ) {
        self.interactions.set_indexed_angle(i, j, k, potential);
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Set the proper-dihedral potential for the canonical order of `(i, j, k, m)`.
    ///
    /// The potential is evaluated at [`Dihedral::new`] order. That angle equals
    /// the angle of the reversed atom order, so torsion phases stay as written.
    pub fn set_indexed_dihedral_potential(
        &mut self,
        i: usize,
        j: usize,
        k: usize,
        m: usize,
        potential: Box<dyn DihedralPotential>,
    ) {
        let dihedral = Dihedral::new(i, j, k, m);
        self.interactions.set_indexed_dihedral(
            dihedral.i(),
            dihedral.j(),
            dihedral.k(),
            dihedral.m(),
            potential,
        );
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Add an improper dihedral. It does not change bond-path exclusions.
    pub fn add_improper_dihedral(
        &mut self,
        i: usize,
        j: usize,
        k: usize,
        m: usize,
        potential: Box<dyn DihedralPotential>,
    ) {
        self.interactions.add_improper(ExplicitDihedral {
            i,
            j,
            k,
            m,
            potential,
        });
        self.bonded_revision = NEXT_BONDED_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Record a Lennard-Jones multiplier for the unordered pair `(i, j)`.
    ///
    /// A value of `0` excludes the pair. The factor replaces the restriction
    /// scale for every bond path except a 1–2 or 1–3 pair, which keeps the
    /// restriction. Amber 1–4 interactions use `1/SCNB` (default `1/2`).
    pub fn set_lennard_jones_scale(&mut self, i: usize, j: usize, scale: f64) {
        self.interactions.set_lj_scale(i, j, scale);
        self.pair_revision = NEXT_PAIR_REVISION.fetch_add(1, Ordering::Relaxed);
    }

    /// Scale applied to the Lennard-Jones interaction of atoms `i` and `j`.
    ///
    /// `None` means the pair is excluded. The scale multiplies energy, force,
    /// and virial from the unscaled pair potential.
    #[allow(clippy::float_cmp)]
    pub fn pair_scale(&self, i: usize, j: usize, path: BondPath) -> Option<f64> {
        let potential = self.pair_potential(i, j)?;
        let info = potential.restriction().information(path);
        let bonded =
            matches!(path, BondPath::OneBond | BondPath::TwoBonds | BondPath::SameParticle);
        if bonded {
            if info.excluded {
                None
            } else {
                Some(info.scaling)
            }
        } else if let Some(scale) = self.interactions.lj_scale(i, j) {
            if scale == 0.0 {
                None
            } else {
                Some(scale)
            }
        } else if info.excluded {
            None
        } else {
            Some(info.scaling)
        }
    }

    /// Get the bond potential acting between the particles at indexes `i` and
    /// `j`.
    ///
    /// An index-addressed potential takes priority over the atom-type potential.
    pub fn bond_potential(&self, i: usize, j: usize) -> Option<&dyn BondPotential> {
        if let Some(potential) = self.interactions.indexed_bond(i, j) {
            return Some(potential);
        }
        let kind_i = self.particles().kind[i];
        let kind_j = self.particles().kind[j];
        return self.interactions.bond((kind_i, kind_j));
    }

    /// Get the angle potential acting between the particles at indexes `i`, `j`
    /// and `k`.
    ///
    /// An index-addressed potential takes priority over the atom-type potential.
    pub fn angle_potential(&self, i: usize, j: usize, k: usize) -> Option<&dyn AnglePotential> {
        if let Some(potential) = self.interactions.indexed_angle(i, j, k) {
            return Some(potential);
        }
        let kind_i = self.particles().kind[i];
        let kind_j = self.particles().kind[j];
        let kind_k = self.particles().kind[k];
        return self.interactions.angle((kind_i, kind_j, kind_k));
    }

    /// Get the dihedral angles potential acting between the particles at
    /// indexes `i`, `j`, `k` and `m`.
    ///
    /// An index-addressed potential takes priority over the atom-type potential.
    /// The lookup order is the order passed in, which for a bond-graph dihedral
    /// is the canonical [`Dihedral`] order.
    pub fn dihedral_potential(
        &self,
        i: usize,
        j: usize,
        k: usize,
        m: usize,
    ) -> Option<&dyn DihedralPotential> {
        if let Some(potential) = self.interactions.indexed_dihedral(i, j, k, m) {
            return Some(potential);
        }
        let kind_i = self.particles().kind[i];
        let kind_j = self.particles().kind[j];
        let kind_k = self.particles().kind[k];
        let kind_m = self.particles().kind[m];
        return self.interactions.dihedral((kind_i, kind_j, kind_k, kind_m));
    }

    /// Get the coulombic interaction for the system
    pub fn coulomb_potential(&self) -> Option<&dyn CoulombicPotential> {
        self.interactions.coulomb.as_deref()
    }

    /// Real-space cutoff of the active Coulomb solver, if any.
    pub fn coulomb_cutoff(&self) -> Option<f64> {
        self.coulomb_potential().and_then(|p| p.cutoff())
    }

    /// Get all global interactions for the system
    pub fn global_potentials(&self) -> &[Box<dyn GlobalPotential>] {
        &self.interactions.globals
    }

    /// Get maximum cutoff from `coulomb`, `pairs` and `global` interactions.
    pub fn maximum_cutoff(&self) -> Option<f64> {
        self.interactions.maximum_cutoff()
    }
}

use crate::compute::Compute;
use crate::compute::Forces;
use crate::compute::Temperature;
use crate::compute::Volume;
use crate::compute::{KineticEnergy, PotentialEnergy, TotalEnergy};
use crate::compute::{Pressure, Stress, Virial};
use crate::compute::{PressureAtTemperature, StressAtTemperature};

/// Functions to get physical properties of a system.
impl System {
    /// Get the number of degrees of freedom in the system
    pub fn degrees_of_freedom(&self) -> usize {
        match self.simulated_degrees_of_freedom {
            DegreesOfFreedom::Particles => 3 * self.size(),
            DegreesOfFreedom::Frozen(frozen) => 3 * self.size() - frozen,
            DegreesOfFreedom::Molecules => 3 * self.molecules().count(),
        }
    }

    /// Get the kinetic energy of the system.
    pub fn kinetic_energy(&self) -> f64 {
        KineticEnergy.compute(self)
    }

    /// Get the potential energy of the system.
    pub fn potential_energy(&self) -> f64 {
        PotentialEnergy.compute(self)
    }

    /// Get the total energy of the system.
    pub fn total_energy(&self) -> f64 {
        TotalEnergy.compute(self)
    }

    /// Get the temperature of the system.
    pub fn temperature(&self) -> f64 {
        match self.external_temperature {
            Some(value) => value,
            None => Temperature.compute(self),
        }
    }

    /// Get the volume of the system.
    pub fn volume(&self) -> f64 {
        Volume.compute(self)
    }

    /// Get the virial of the system as a tensor
    ///
    /// Constraint forces applied by the molecular-dynamics integrators are
    /// not included.
    pub fn virial(&self) -> Matrix3 {
        Virial.compute(self)
    }

    /// Get the pressure of the system from the virial equation, at the system
    /// instantaneous temperature.
    ///
    /// Constraint forces applied by the molecular-dynamics integrators are
    /// not included, including in fixed-volume simulations.
    pub fn pressure(&self) -> f64 {
        match self.external_temperature {
            Some(temperature) => PressureAtTemperature {
                temperature: temperature,
            }
            .compute(self),
            None => Pressure.compute(self),
        }
    }

    /// Get the stress tensor of the system from the virial equation.
    ///
    /// Constraint forces applied by the molecular-dynamics integrators are
    /// not included, including in fixed-volume simulations.
    pub fn stress(&self) -> Matrix3 {
        match self.external_temperature {
            Some(temperature) => StressAtTemperature {
                temperature: temperature,
            }
            .compute(self),
            None => Stress.compute(self),
        }
    }

    /// Compute the system stress tensor from a precomputed [`AtomicVirial`]
    /// tensor (for example returned alongside forces by a GPU force provider).
    ///
    /// Returns `None` when the system uses `DegreesOfFreedom::Molecules`
    /// (which requires [`MolecularVirial`]) or an infinite unit cell.
    pub fn stress_from_atomic_virial(&self, atomic_virial: Matrix3) -> Option<Matrix3> {
        if self.cell.is_infinite()
            || matches!(self.simulated_degrees_of_freedom, DegreesOfFreedom::Molecules)
        {
            return None;
        }
        let volume = self.volume();
        match self.external_temperature {
            Some(temperature) => {
                assert!(temperature >= 0.0);
                if volume <= 0.0 {
                    return Some(Matrix3::zero());
                }
                let dof = self.degrees_of_freedom() as f64;
                let kinetic = dof / 3.0 * crate::consts::K_BOLTZMANN * temperature * Matrix3::one();
                Some((kinetic + atomic_virial) / volume)
            }
            None => {
                let mut kinetic = Matrix3::zero();
                let particles = self.particles();
                for (&mass, velocity) in particles.mass.iter().zip(particles.velocity.iter()) {
                    kinetic += mass * velocity.tensorial(velocity);
                }
                Some((kinetic + atomic_virial) / volume)
            }
        }
    }

    /// Get the forces acting on all the particles in the system
    pub fn forces(&self) -> Vec<Vector3D> {
        let mut forces = Vec::with_capacity(self.size());
        self.forces_into(&mut forces);
        forces
    }

    /// Fallibly compute the forces acting on all the particles in the system.
    pub fn try_forces(&self) -> Result<Vec<Vector3D>, ForceError> {
        let mut forces = Vec::with_capacity(self.size());
        self.try_forces_into(&mut forces)?;
        Ok(forces)
    }

    /// Compute the forces acting on all the particles in the system, reusing
    /// the allocation of the provided `buffer`. This avoids allocating a new
    /// `Vec` on every step of a simulation. On the default CPU path the
    /// buffer's storage is reused in place.
    pub fn forces_into(&self, buffer: &mut Vec<Vector3D>) {
        self.try_forces_into(buffer).unwrap_or_else(|error| panic!("{error}"));
    }

    /// Fallibly compute forces into reusable `buffer`, propagating typed
    /// [`ForceError`] failures from strict force providers without panicking.
    pub fn try_forces_into(&self, buffer: &mut Vec<Vector3D>) -> Result<(), ForceError> {
        if let Some(ref provider) = self.force_provider {
            provider.try_forces_into(self, buffer)
        } else {
            Forces.compute_into(self, buffer);
            Ok(())
        }
    }

    /// Compute forces and the full atomic virial tensor in a single device pass
    /// when supported by the active force provider. Returns `Ok(None)` when no
    /// provider is attached or when the provider defers to the regular CPU path.
    pub fn try_forces_and_virial_into(
        &self,
        buffer: &mut Vec<Vector3D>,
    ) -> Result<Option<Matrix3>, ForceError> {
        if let Some(ref provider) = self.force_provider {
            provider.try_forces_and_virial_into(self, buffer)
        } else {
            Ok(None)
        }
    }
}

impl System {
    /// Check the system before running a simulation
    pub fn check(&self) {
        self.check_potentials();
    }

    fn check_potentials(&self) {
        // Check pairs
        let mut representatives = std::collections::BTreeMap::new();
        for (i, &kind) in self.particles().kind.iter().enumerate() {
            let entry = representatives.entry(kind).or_insert((i, 0_usize));
            entry.1 += 1;
        }
        let kinds: Vec<_> = representatives.into_iter().collect();
        for (a, &(kind_i, (i, count))) in kinds.iter().enumerate() {
            for &(kind_j, (j, _)) in &kinds[a..] {
                if kind_i == kind_j && count < 2 {
                    continue;
                }
                if self.interactions.pair((kind_i, kind_j)).is_none() {
                    warn_once!(
                        "no potential defined for the pair {:?}",
                        self.sorted_names_pair(i, j)
                    );
                }
            }
        }

        // check molecular potentials
        for molecule in self.molecules() {
            for bond in molecule.bonds() {
                let kind_i = self.particles().kind[bond.i()];
                let kind_j = self.particles().kind[bond.j()];
                if self.interactions.bond((kind_i, kind_j)).is_none() {
                    warn_once!(
                        "no potential defined for the bond {:?}",
                        self.sorted_names_pair(bond.i(), bond.j())
                    );
                }
            }

            for angle in molecule.angles() {
                let kind_i = self.particles().kind[angle.i()];
                let kind_j = self.particles().kind[angle.j()];
                let kind_k = self.particles().kind[angle.k()];
                if self.interactions.angle((kind_i, kind_j, kind_k)).is_none() {
                    warn_once!(
                        "no potential defined for the angle {:?}",
                        self.sorted_names_angle(angle.i(), angle.j(), angle.k())
                    );
                }
            }

            for dihedral in molecule.dihedrals() {
                let kind_i = self.particles().kind[dihedral.i()];
                let kind_j = self.particles().kind[dihedral.j()];
                let kind_k = self.particles().kind[dihedral.k()];
                let kind_m = self.particles().kind[dihedral.m()];
                if self.interactions.dihedral((kind_i, kind_j, kind_k, kind_m)).is_none() {
                    warn_once!(
                        "no potential defined for the dihedral angle {:?}",
                        self.sorted_names_dihedral(
                            dihedral.i(),
                            dihedral.j(),
                            dihedral.k(),
                            dihedral.m()
                        )
                    );
                }
            }
        }

        // check the need for a coulombic potential
        let charge2 = self.particles().charge.iter().map(|q| q * q).sum::<f64>();
        if charge2 > 1e-3 && self.interactions.coulomb.is_none() {
            warn_once!("no coulombic potential solver defined, but the system is charged");
        }
    }

    fn sorted_names_pair(&self, i: usize, j: usize) -> (&str, &str) {
        // Use the same sorting as interactions
        let name_i = &self.particles().name[i];
        let name_j = &self.particles().name[j];
        if name_i < name_j {
            (name_i, name_j)
        } else {
            (name_j, name_i)
        }
    }

    fn sorted_names_angle(&self, i: usize, j: usize, k: usize) -> (&str, &str, &str) {
        // Use the same sorting as interactions
        let name_i = &self.particles().name[i];
        let name_j = &self.particles().name[j];
        let name_k = &self.particles().name[k];
        if name_i < name_k {
            (name_i, name_j, name_k)
        } else {
            (name_k, name_j, name_i)
        }
    }

    fn sorted_names_dihedral(
        &self,
        i: usize,
        j: usize,
        k: usize,
        m: usize,
    ) -> (&str, &str, &str, &str) {
        // Use the same sorting as interactions
        let name_i = &self.particles().name[i];
        let name_j = &self.particles().name[j];
        let name_k = &self.particles().name[k];
        let name_m = &self.particles().name[m];

        match (max(name_i, name_j), max(name_k, name_m)) {
            (ij, km) if ij == km => {
                if min(name_i, name_j) < min(name_k, name_m) {
                    (name_i, name_j, name_k, name_m)
                } else {
                    (name_m, name_k, name_j, name_i)
                }
            }
            (ij, km) if ij < km => (name_i, name_j, name_k, name_m),
            (_, _) => (name_m, name_k, name_j, name_i),
        }
    }
}

impl Deref for System {
    type Target = Configuration;

    fn deref(&self) -> &Configuration {
        &self.configuration
    }
}

impl DerefMut for System {
    fn deref_mut(&mut self) -> &mut Configuration {
        &mut self.configuration
    }
}

#[cfg(test)]
mod tests {
    use crate::compute::Compute;
    use crate::compute::Forces;
    use crate::energy::{LennardJones, PairInteraction};
    use crate::Vector3D;
    use crate::{Molecule, Particle, ParticleKind, System};

    // Force capping tests
    #[test]
    fn test_force_capping_disabled() {
        // Test that force capping is disabled by default
        let system = System::new();
        assert_eq!(system.get_force_capping(), None);
    }

    #[test]
    fn test_force_capping_enabled() {
        // Test setting force capping
        let mut system = System::new();
        system.set_force_capping(Some(1000.0));
        assert_eq!(system.get_force_capping(), Some(1000.0));
    }

    #[test]
    fn test_force_capping_disabled_explicitly() {
        // Test disabling force capping
        let mut system = System::new();
        system.set_force_capping(Some(1000.0));
        assert_eq!(system.get_force_capping(), Some(1000.0));

        system.disable_force_capping();
        assert_eq!(system.get_force_capping(), None);
    }

    #[test]
    fn test_force_capping_internal_config() {
        // Test internal force_capping_config method
        let mut system = System::new();

        // Disabled
        let (enabled, max_force) = system.force_capping_config();
        assert!(!enabled);
        assert_eq!(max_force, f64::MAX);

        // Enabled
        system.set_force_capping(Some(500.0));
        let (enabled, max_force) = system.force_capping_config();
        assert!(enabled);
        assert_eq!(max_force, 500.0);
    }

    #[test]
    #[should_panic(expected = "Force capping limit must be positive")]
    fn test_force_capping_negative() {
        // Test that negative force cap is rejected
        let mut system = System::new();
        system.set_force_capping(Some(-100.0));
    }

    #[test]
    #[should_panic(expected = "Force capping limit must be positive")]
    fn test_force_capping_zero() {
        // Test that zero force cap is rejected
        let mut system = System::new();
        system.set_force_capping(Some(0.0));
    }

    #[test]
    fn test_force_capping_limits_forces() {
        // Test that forces are actually limited
        let mut system = System::new();
        system.cell = crate::UnitCell::cubic(25.0); // Larger cell to accommodate cutoff

        // Add two particles very close together to generate large force
        let mut p1 = Particle::new("Ar");
        p1.position = Vector3D::new(12.5, 12.5, 12.5);
        p1.mass = 39.948;
        p1.charge = 0.0;

        let mut p2 = Particle::new("Ar");
        p2.position = Vector3D::new(12.6, 12.5, 12.5); // Very close!
        p2.mass = 39.948;
        p2.charge = 0.0;

        system.add_molecule(Molecule::new(p1));
        system.add_molecule(Molecule::new(p2));

        // Set up Lennard-Jones potential
        let lj = LennardJones {
            epsilon: 1.0,
            sigma: 3.4,
        };
        system.set_pair_potential(("Ar", "Ar"), PairInteraction::new(Box::new(lj), 10.0));

        // Compute forces without capping
        let forces_uncapped = Forces.compute(&system);
        let max_uncapped = forces_uncapped.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);

        // Compute forces with capping
        system.set_force_capping(Some(100.0));
        let forces_capped = Forces.compute(&system);
        let max_capped = forces_capped.iter().map(|f| f.norm()).fold(0.0_f64, f64::max);

        // With capping, max force should be <= to cap
        assert!(max_capped <= 100.0 + 1e-10); // Add small tolerance

        // Without capping, force should be much larger (due to very close particles)
        assert!(max_uncapped > 100.0);
    }

    // Original tests continue below

    #[test]
    #[should_panic(expected = "External temperature must be positive")]
    fn negative_simulated_temperature() {
        let mut system = System::new();
        system.simulated_temperature(Some(-1.0));
    }

    #[test]
    fn deref() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("H")));
        system.add_molecule(Molecule::new(Particle::new("O")));
        system.add_molecule(Molecule::new(Particle::new("H")));
        assert_eq!(system.molecules().count(), 3);

        // This uses deref_mut
        let _ = system.add_bond(0, 1);
        let _ = system.add_bond(2, 1);

        // This uses deref
        assert_eq!(system.molecules().count(), 1);
    }

    #[test]
    fn add_molecule() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("H")));
        system.add_molecule(Molecule::new(Particle::new("O")));
        system.add_molecule(Molecule::new(Particle::new("H")));

        assert_eq!(system.particles().kind[0], ParticleKind(0));
        assert_eq!(system.particles().kind[1], ParticleKind(1));
        assert_eq!(system.particles().kind[2], ParticleKind(0));
    }

    #[test]
    fn composition() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("H")));
        system.add_molecule(Molecule::new(Particle::new("O")));
        system.add_molecule(Molecule::new(Particle::new("O")));
        system.add_molecule(Molecule::new(Particle::new("H")));
        system.add_molecule(Molecule::new(Particle::new("C")));
        system.add_molecule(Molecule::new(Particle::new("U")));
        system.add_molecule(Molecule::new(Particle::new("H")));

        let composition = system.composition();
        assert_eq!(composition.particles(ParticleKind(0)), 3);
        assert_eq!(composition.particles(ParticleKind(1)), 2);
        assert_eq!(composition.particles(ParticleKind(2)), 1);
        assert_eq!(composition.particles(ParticleKind(3)), 1);
    }

    #[test]
    fn missing_interaction() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("He")));
        system.add_molecule(Molecule::new(Particle::new("He")));
        system.add_molecule(Molecule::new(Particle::new("He")));
        system.add_molecule(Molecule::new(Particle::new("He")));
        assert!(system.pair_potential(0, 0).is_none());
        assert!(system.bond_potential(0, 0).is_none());
        assert!(system.angle_potential(0, 0, 0).is_none());
        assert!(system.dihedral_potential(0, 0, 0, 0).is_none());
    }

    #[test]
    fn check_potentials() {
        use std::fmt::Write;
        use std::sync::{Arc, Mutex};
        struct TestLogger {
            message: Arc<Mutex<String>>,
        }

        impl log::Log for TestLogger {
            fn enabled(&self, _: &log::Metadata<'_>) -> bool {
                true
            }

            fn log(&self, record: &log::Record<'_>) {
                if record.level() == log::Level::Warn {
                    let mut message = self.message.lock().unwrap();
                    writeln!(&mut *message, "{}", record.args()).unwrap();
                }
            }

            fn flush(&self) {}
        }

        let message = Arc::new(Mutex::new(String::from("\n")));
        let logger = TestLogger {
            message: message.clone(),
        };
        log::set_boxed_logger(Box::new(logger)).unwrap();
        log::set_max_level(log::LevelFilter::Info);

        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("He")));
        system.add_molecule(Molecule::new(Particle::new("He")));
        system.add_molecule(Molecule::new(Particle::new("Ar")));
        system.add_molecule(Molecule::new(Particle::new("Ar")));
        let _ = system.add_bond(0, 1);
        let _ = system.add_bond(1, 2);
        let _ = system.add_bond(2, 3);

        system.check();

        let expected_warnings = r#"
no potential defined for the pair ("He", "He")
no potential defined for the pair ("Ar", "He")
no potential defined for the pair ("Ar", "Ar")
no potential defined for the bond ("He", "He")
no potential defined for the bond ("Ar", "Ar")
no potential defined for the bond ("Ar", "He")
no potential defined for the angle ("Ar", "Ar", "He")
no potential defined for the angle ("Ar", "He", "He")
no potential defined for the dihedral angle ("Ar", "Ar", "He", "He")
"#;

        let messages = message.lock().unwrap();
        assert_eq!(expected_warnings.lines().count(), messages.lines().count());
        for line in messages.lines() {
            assert!(expected_warnings.contains(line));
        }
    }

    #[test]
    fn topology_revision_tracks_structural_but_not_phase_space_mutations() {
        let mut system = System::with_cell(crate::UnitCell::cubic(20.0));
        let r0 = system.topology_revision();
        system.add_molecule(Molecule::new(Particle::new("O")));
        let r1 = system.topology_revision();
        assert_ne!(r0, r1);
        system.add_molecule(Molecule::new(Particle::new("H")));
        let r2 = system.topology_revision();
        assert_ne!(r1, r2);

        // Phase-space-only mutation preserves topology_revision.
        system.positions_mut()[0] = Vector3D::new(1.0, 2.0, 3.0);
        system.velocities_mut()[0] = Vector3D::new(0.1, 0.2, 0.3);
        let (pos, vel) = system.positions_and_velocities_mut();
        pos[1] = Vector3D::new(2.0, 2.0, 3.0);
        vel[1] = Vector3D::new(-0.1, 0.0, 0.0);
        let (masses, pos2, vel2) = system.phase_space_with_masses_mut();
        assert_eq!(masses.len(), 2);
        pos2[0][0] += 0.5;
        vel2[0][0] += 0.01;
        assert_eq!(system.topology_revision(), r2);

        // Structural mutations and general particles_mut bump topology_revision.
        let _ = system.add_bond(0, 1);
        let r3 = system.topology_revision();
        assert_ne!(r2, r3);
        system.particles_mut().charge[0] = -0.8;
        let r4 = system.topology_revision();
        assert_ne!(r3, r4);
        system.set_atom_labels(vec![
            crate::AtomLabel {
                atom: "O".into(),
                residue: "WAT".into(),
                residue_number: 1,
                atomic_number: 8,
            },
            crate::AtomLabel {
                atom: "H".into(),
                residue: "WAT".into(),
                residue_number: 1,
                atomic_number: 1,
            },
        ]);
        let r5 = system.topology_revision();
        assert_ne!(r4, r5);
    }

    #[test]
    fn try_forces_into_propagates_typed_provider_error_without_panicking() {
        use crate::{ForceError, ForceProvider};
        use std::sync::Arc;

        struct FailingProvider;
        impl ForceProvider for FailingProvider {
            fn forces(&self, _: &System) -> Vec<Vector3D> {
                panic!("infallible forces() should not be called by try_forces_into")
            }
            fn try_forces_into(&self, _: &System, _: &mut Vec<Vector3D>) -> Result<(), ForceError> {
                Err(ForceError::GpuFallback {
                    reason: "triclinic test cell".into(),
                })
            }
        }

        let mut system = System::with_cell(crate::UnitCell::cubic(10.0));
        system.add_molecule(Molecule::new(Particle::new("Ar")));
        system.set_force_provider(Arc::new(FailingProvider));

        let mut buf = Vec::new();
        let err = system.try_forces_into(&mut buf).unwrap_err();
        assert_eq!(
            err,
            ForceError::GpuFallback {
                reason: "triclinic test cell".into(),
            }
        );
    }

    #[test]
    fn bonded_revision_and_gpu_bonded_desc_cover_all_builtin_potentials() {
        use crate::energy::{
            CosineHarmonic, GpuBondedPotential, Harmonic, Morse, NullPotential, Potential, Torsion,
            TorsionSum,
        };

        assert_eq!(NullPotential.gpu_bonded_desc(), Some(GpuBondedPotential::Null));
        assert_eq!(
            Harmonic { k: 10.0, x0: 1.5 }.gpu_bonded_desc(),
            Some(GpuBondedPotential::Harmonic { k: 10.0, x0: 1.5 })
        );
        assert_eq!(
            CosineHarmonic::new(20.0, 1.2).gpu_bonded_desc(),
            Some(GpuBondedPotential::CosineHarmonic {
                k: 20.0,
                cos_x0: 1.2_f64.cos(),
            })
        );
        assert_eq!(
            Morse {
                a: 2.0,
                depth: 3.0,
                x0: 1.1
            }
            .gpu_bonded_desc(),
            Some(GpuBondedPotential::Morse {
                a: 2.0,
                depth: 3.0,
                x0: 1.1,
            })
        );
        assert_eq!(
            Torsion {
                n: 3,
                k: 0.5,
                delta: 0.25
            }
            .gpu_bonded_desc(),
            Some(GpuBondedPotential::Torsion {
                n: 3,
                k: 0.5,
                delta: 0.25,
            })
        );
        assert_eq!(
            TorsionSum::new(vec![
                Torsion {
                    n: 1,
                    k: 0.2,
                    delta: 0.0
                },
                Torsion {
                    n: 2,
                    k: 0.4,
                    delta: 3.14
                },
            ])
            .gpu_bonded_desc(),
            Some(GpuBondedPotential::TorsionSum(vec![(1, 0.2, 0.0), (2, 0.4, 3.14)]))
        );

        let mut system = System::with_cell(crate::UnitCell::cubic(20.0));
        let mut r = system.bonded_revision();
        let next = |sys: &System, prev: &mut u64| {
            let cur = sys.bonded_revision();
            assert!(cur > *prev, "expected bonded_revision to advance");
            *prev = cur;
        };
        system.set_bond_potential(("A", "B"), Box::new(Harmonic { k: 1.0, x0: 1.0 }));
        next(&system, &mut r);
        system.set_angle_potential(("A", "B", "C"), Box::new(CosineHarmonic::new(2.0, 1.8)));
        next(&system, &mut r);
        system.set_dihedral_potential(
            ("A", "B", "C", "D"),
            Box::new(Torsion {
                n: 2,
                k: 0.5,
                delta: 0.0,
            }),
        );
        next(&system, &mut r);
        system.set_indexed_bond_potential(0, 1, Box::new(Harmonic { k: 2.0, x0: 1.1 }));
        next(&system, &mut r);
        system.set_indexed_angle_potential(0, 1, 2, Box::new(Harmonic { k: 3.0, x0: 1.9 }));
        next(&system, &mut r);
        system.set_indexed_dihedral_potential(
            0,
            1,
            2,
            3,
            Box::new(Torsion {
                n: 3,
                k: 0.3,
                delta: 0.1,
            }),
        );
        next(&system, &mut r);
        system.add_improper_dihedral(
            0,
            1,
            2,
            3,
            Box::new(Torsion {
                n: 2,
                k: 1.0,
                delta: std::f64::consts::PI,
            }),
        );
        next(&system, &mut r);
    }
}
