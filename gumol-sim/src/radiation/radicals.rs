// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Radiation-induced radical generation and tracking.
//!
//! When ionizing radiation deposits energy in an aqueous biological system
//! the dominant damage pathway is *indirect*: water radiolysis produces
//! reactive oxygen species (ROS) that then attack biomolecules.
//!
//! The primary water radiolysis products are:
//!
//! | Species       | Symbol   | Yield (G-value) per 100 eV |
//! |---------------|----------|----------------------------|
//! | Hydroxyl      | •OH      | 2.7                        |
//! | Hydrated e⁻   | e⁻_aq   | 2.6                        |
//! | Hydrogen atom | H•       | 0.6                        |
//! | Hydrogen peroxide | H₂O₂ | 0.7                       |
//! | Superoxide    | O₂⁻•    | ~0.0 (secondary)           |
//!
//! This module provides:
//!
//! - [`RadicalSpecies`] -- Enum of tracked radical/ROS species.
//! - [`RadicalInventory`] -- Bookkeeping for radical populations generated
//!   by energy deposition events along a radiation track.
//! - [`WaterRadiolysis`] -- G-value-based radical yield calculator.
//! - [`RadicalKinetics`] -- First-order scavenging and recombination
//!   kinetics for radical decay.

use gumol_core::Vector3D;
use log::info;

use super::track::RadiationTrack;

// ───────────────────────────────── species ─────────────────────────────────

/// Reactive species tracked during radiolysis simulation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RadicalSpecies {
    /// Hydroxyl radical (•OH) -- primary oxidant, attacks DNA/protein.
    Hydroxyl,
    /// Hydrated electron (e⁻_aq) -- reductant.
    HydratedElectron,
    /// Hydrogen atom (H•).
    HydrogenAtom,
    /// Hydrogen peroxide (H₂O₂) -- longer-lived ROS.
    HydrogenPeroxide,
    /// Superoxide radical anion (O₂⁻•) -- substrate for SOD.
    Superoxide,
    /// Molecular hydrogen (H₂).
    MolecularHydrogen,
}

impl RadicalSpecies {
    /// Diffusion coefficient in water at 25 °C (cm²/s).
    pub fn diffusion_coefficient(&self) -> f64 {
        match self {
            RadicalSpecies::Hydroxyl => 2.8e-5,
            RadicalSpecies::HydratedElectron => 4.9e-5,
            RadicalSpecies::HydrogenAtom => 7.0e-5,
            RadicalSpecies::HydrogenPeroxide => 1.4e-5,
            RadicalSpecies::Superoxide => 1.75e-5,
            RadicalSpecies::MolecularHydrogen => 5.0e-5,
        }
    }

    /// Typical lifetime before scavenging/recombination (seconds).
    ///
    /// Approximate in dilute aqueous solution at physiological conditions.
    pub fn typical_lifetime(&self) -> f64 {
        match self {
            RadicalSpecies::Hydroxyl => 1e-9, // ~1 ns
            RadicalSpecies::HydratedElectron | RadicalSpecies::HydrogenAtom => 1e-6, // ~1 µs
            RadicalSpecies::HydrogenPeroxide | RadicalSpecies::Superoxide => 1e-3, // ~1 ms
            RadicalSpecies::MolecularHydrogen => 1.0, // stable
        }
    }

    /// Whether this species is an oxidant (causes oxidative damage).
    pub fn is_oxidant(&self) -> bool {
        matches!(
            self,
            RadicalSpecies::Hydroxyl
                | RadicalSpecies::HydrogenPeroxide
                | RadicalSpecies::Superoxide
        )
    }
}

impl std::fmt::Display for RadicalSpecies {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RadicalSpecies::Hydroxyl => write!(f, "•OH"),
            RadicalSpecies::HydratedElectron => write!(f, "e⁻_aq"),
            RadicalSpecies::HydrogenAtom => write!(f, "H•"),
            RadicalSpecies::HydrogenPeroxide => write!(f, "H₂O₂"),
            RadicalSpecies::Superoxide => write!(f, "O₂⁻•"),
            RadicalSpecies::MolecularHydrogen => write!(f, "H₂"),
        }
    }
}

// ────────────────────────────── localized radical ─────────────────────────

/// A radical at a specific location in the simulation volume.
#[derive(Debug, Clone)]
pub struct LocalizedRadical {
    /// Species type.
    pub species: RadicalSpecies,
    /// Position in the simulation box (Å).
    pub position: Vector3D,
    /// Number of molecules of this species at this location.
    pub count: f64,
    /// Remaining lifetime (seconds).  Decremented by kinetics.
    pub remaining_lifetime: f64,
}

// ───────────────────────────── radical inventory ──────────────────────────

/// Bookkeeping for all radicals produced by radiation in a simulation.
///
/// Tracks spatially-resolved radical populations and provides summary
/// statistics for downstream damage assessment.
pub struct RadicalInventory {
    /// All localized radicals.
    radicals: Vec<LocalizedRadical>,
}

impl<'a> IntoIterator for &'a RadicalInventory {
    type Item = &'a LocalizedRadical;
    type IntoIter = std::slice::Iter<'a, LocalizedRadical>;

    fn into_iter(self) -> Self::IntoIter {
        self.radicals.iter()
    }
}

impl<'a> IntoIterator for &'a mut RadicalInventory {
    type Item = &'a mut LocalizedRadical;
    type IntoIter = std::slice::IterMut<'a, LocalizedRadical>;

    fn into_iter(self) -> Self::IntoIter {
        self.radicals.iter_mut()
    }
}

impl RadicalInventory {
    /// Create an empty inventory.
    pub fn new() -> RadicalInventory {
        RadicalInventory {
            radicals: Vec::new(),
        }
    }

    /// Add a localized radical.
    pub fn add(&mut self, radical: LocalizedRadical) {
        self.radicals.push(radical);
    }

    /// Total count of a given species across all locations.
    pub fn total_count(&self, species: RadicalSpecies) -> f64 {
        self.radicals.iter().filter(|r| r.species == species).map(|r| r.count).sum()
    }

    /// Total count of all oxidant species.
    pub fn total_oxidants(&self) -> f64 {
        self.radicals.iter().filter(|r| r.species.is_oxidant()).map(|r| r.count).sum()
    }

    /// Number of distinct radical locations.
    pub fn num_sites(&self) -> usize {
        self.radicals.len()
    }

    /// Iterate over all radicals.
    pub fn iter(&self) -> std::slice::Iter<'_, LocalizedRadical> {
        self.radicals.iter()
    }

    /// Mutable iterator (for kinetics updates).
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, LocalizedRadical> {
        self.radicals.iter_mut()
    }

    /// Remove radicals whose count has decayed below a threshold.
    pub fn prune(&mut self, threshold: f64) {
        self.radicals.retain(|r| r.count > threshold);
    }

    /// Find radicals within `radius` Å of a given position.
    pub fn within_radius(&self, center: &Vector3D, radius: f64) -> Vec<&LocalizedRadical> {
        let r2 = radius * radius;
        self.radicals
            .iter()
            .filter(|rad| {
                let d = rad.position - *center;
                d.norm2() < r2
            })
            .collect()
    }
}

impl std::fmt::Display for RadicalInventory {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== Radical Inventory ===")?;
        writeln!(f, "Sites: {}", self.num_sites())?;
        writeln!(f, "•OH:     {:.1}", self.total_count(RadicalSpecies::Hydroxyl))?;
        writeln!(f, "e⁻_aq:   {:.1}", self.total_count(RadicalSpecies::HydratedElectron))?;
        writeln!(f, "H•:      {:.1}", self.total_count(RadicalSpecies::HydrogenAtom))?;
        writeln!(f, "H₂O₂:   {:.1}", self.total_count(RadicalSpecies::HydrogenPeroxide))?;
        writeln!(f, "O₂⁻•:   {:.1}", self.total_count(RadicalSpecies::Superoxide))?;
        writeln!(f, "Oxidants: {:.1}", self.total_oxidants())?;
        Ok(())
    }
}

// ───────────────────────────── water radiolysis ──────────────────────────

/// G-value-based radical yield from water radiolysis.
///
/// G-values represent the number of molecules of a species produced per
/// 100 eV of absorbed energy. They depend on LET: high-LET radiation
/// produces more recombination in the dense track core, altering yields.
///
/// Default G-values are for low-LET radiation (gamma, fast electrons).
/// LET-dependent corrections are applied automatically.
pub struct WaterRadiolysis {
    // Base G-values (molecules per 100 eV) for low-LET radiation
    g_hydroxyl: f64,
    g_hydrated_electron: f64,
    g_hydrogen_atom: f64,
    g_hydrogen_peroxide: f64,
    g_molecular_hydrogen: f64,
    /// Dissolved O₂ concentration (mol/L). Controls superoxide yield
    /// from e⁻_aq + O₂ → O₂⁻•.
    oxygen_concentration: f64,
}

impl WaterRadiolysis {
    /// Create with default G-values for low-LET radiation in aerated water.
    pub fn new() -> WaterRadiolysis {
        WaterRadiolysis {
            g_hydroxyl: 2.7,
            g_hydrated_electron: 2.6,
            g_hydrogen_atom: 0.6,
            g_hydrogen_peroxide: 0.7,
            g_molecular_hydrogen: 0.45,
            oxygen_concentration: 2.5e-4, // air-saturated water at 37°C
        }
    }

    /// Set dissolved oxygen concentration (mol/L).
    ///
    /// Controls the fraction of hydrated electrons converted to superoxide.
    /// Typical: 2.5e-4 M (air-saturated), 0 (anoxic).
    pub fn set_oxygen_concentration(&mut self, concentration: f64) {
        assert!(concentration >= 0.0);
        self.oxygen_concentration = concentration;
    }

    /// Override base G-values.
    pub fn set_g_values(
        &mut self,
        hydroxyl: f64,
        hydrated_electron: f64,
        hydrogen_atom: f64,
        hydrogen_peroxide: f64,
        molecular_hydrogen: f64,
    ) {
        self.g_hydroxyl = hydroxyl;
        self.g_hydrated_electron = hydrated_electron;
        self.g_hydrogen_atom = hydrogen_atom;
        self.g_hydrogen_peroxide = hydrogen_peroxide;
        self.g_molecular_hydrogen = molecular_hydrogen;
    }

    /// Compute LET-dependent effective G-values.
    ///
    /// At high LET the track core is dense, increasing intra-track
    /// recombination. This reduces radical escape yields:
    ///
    ///   G_eff(LET) ≈ G₀ · exp(-LET / LET₀)
    ///
    /// with LET₀ ~ 100 keV/µm.  H₂O₂ yield *increases* at high LET.
    fn effective_g_values(&self, let_kev_per_um: f64) -> GValues {
        let let0 = 100.0; // characteristic LET (keV/µm)
        let suppression = (-let_kev_per_um / let0).exp();
        let enhancement = 1.0 + 0.5 * (1.0 - suppression);

        // Superoxide fraction from e⁻_aq + O₂
        let o2_scavenging = self.oxygen_scavenging_fraction();

        let g_e_aq = self.g_hydrated_electron * suppression;

        GValues {
            hydroxyl: self.g_hydroxyl * suppression,
            hydrated_electron: g_e_aq * (1.0 - o2_scavenging),
            hydrogen_atom: self.g_hydrogen_atom * suppression,
            hydrogen_peroxide: self.g_hydrogen_peroxide * enhancement,
            superoxide: g_e_aq * o2_scavenging,
            molecular_hydrogen: self.g_molecular_hydrogen * enhancement,
        }
    }

    /// Fraction of hydrated electrons scavenged by O₂.
    ///
    /// k(e⁻_aq + O₂) = 1.9×10¹⁰ M⁻¹s⁻¹; competes with recombination
    /// (effective rate ~3×10⁶ s⁻¹ in the spur).
    fn oxygen_scavenging_fraction(&self) -> f64 {
        let k_o2 = 1.9e10; // M⁻¹s⁻¹
        let k_spur = 3.0e6; // effective spur recombination rate s⁻¹
        let rate_o2 = k_o2 * self.oxygen_concentration;
        rate_o2 / (rate_o2 + k_spur)
    }

    /// Generate radicals from a single energy deposition event.
    ///
    /// Returns localized radicals placed at the deposition `position`.
    pub fn generate_from_deposition(
        &self,
        position: Vector3D,
        deposited_ev: f64,
        let_kev_per_um: f64,
    ) -> Vec<LocalizedRadical> {
        if deposited_ev < 1e-10 {
            return Vec::new();
        }

        let g = self.effective_g_values(let_kev_per_um);
        let scale = deposited_ev / 100.0; // G-values are per 100 eV

        let species_counts = [
            (RadicalSpecies::Hydroxyl, g.hydroxyl * scale),
            (RadicalSpecies::HydratedElectron, g.hydrated_electron * scale),
            (RadicalSpecies::HydrogenAtom, g.hydrogen_atom * scale),
            (RadicalSpecies::HydrogenPeroxide, g.hydrogen_peroxide * scale),
            (RadicalSpecies::Superoxide, g.superoxide * scale),
            (RadicalSpecies::MolecularHydrogen, g.molecular_hydrogen * scale),
        ];

        species_counts
            .iter()
            .filter(|(_, count)| *count > 1e-10)
            .map(|(species, count)| LocalizedRadical {
                species: *species,
                position,
                count: *count,
                remaining_lifetime: species.typical_lifetime(),
            })
            .collect()
    }

    /// Generate radicals along an entire radiation track.
    ///
    /// Deposits radicals at each segment midpoint using the local LET.
    pub fn generate_from_track(&self, track: &RadiationTrack) -> RadicalInventory {
        let mut inventory = RadicalInventory::new();

        for segment in &track.segments {
            let radicals = self.generate_from_deposition(
                segment.midpoint(),
                segment.deposited_energy_ev,
                segment.let_kev_per_um,
            );
            for r in radicals {
                inventory.add(r);
            }
        }

        info!(
            "Generated radicals from {} track: {} sites, {:.0} •OH, {:.0} O₂⁻•",
            track.particle,
            inventory.num_sites(),
            inventory.total_count(RadicalSpecies::Hydroxyl),
            inventory.total_count(RadicalSpecies::Superoxide),
        );

        inventory
    }
}

/// Internal: effective G-values after LET correction.
struct GValues {
    hydroxyl: f64,
    hydrated_electron: f64,
    hydrogen_atom: f64,
    hydrogen_peroxide: f64,
    superoxide: f64,
    molecular_hydrogen: f64,
}

// ───────────────────────────── radical kinetics ──────────────────────────

/// First-order radical decay and scavenging kinetics.
///
/// Advances the radical inventory in time, accounting for:
/// - Natural decay (species-specific lifetimes)
/// - SOD-catalyzed superoxide dismutation (if SOD concentration > 0)
/// - Recombination reactions (simplified)
///
/// This is a homogeneous kinetics model; spatial diffusion is handled
/// implicitly through the species diffusion coefficients and lifetimes.
pub struct RadicalKinetics {
    /// SOD concentration (mol/L). Accelerates superoxide removal.
    concentration: f64,
    /// SOD catalytic turnover rate constant k_cat (s⁻¹). Default: 1×10⁶ s⁻¹.
    k_cat: f64,
    /// SOD Michaelis constant K_m (mol/L). Default: 5×10⁻⁴ mol/L (0.5 mM),
    /// yielding diffusion-limited catalytic efficiency k_cat / K_m = 2×10⁹ M⁻¹s⁻¹.
    k_m: f64,
}

impl RadicalKinetics {
    /// Create kinetics with no SOD present.
    pub fn new() -> RadicalKinetics {
        RadicalKinetics {
            concentration: 0.0,
            k_cat: 1.0e6,
            k_m: 5.0e-4,
        }
    }

    /// Create kinetics with a given SOD concentration.
    ///
    /// Extracellular superoxide dismutase–class scavenging: typical 0.1–1.0 µM
    /// (order-of-magnitude for protein concentrations in some matrices).
    /// Intracellular SOD1/SOD2: 1-10 µM.
    pub fn with_sod(concentration_mol_per_l: f64) -> RadicalKinetics {
        assert!(concentration_mol_per_l >= 0.0);
        RadicalKinetics {
            concentration: concentration_mol_per_l,
            k_cat: 1.0e6,
            k_m: 5.0e-4,
        }
    }

    /// Set SOD kinetic parameters explicitly.
    pub fn set_sod_params(&mut self, k_cat: f64, k_m: f64) {
        assert!(k_cat > 0.0 && k_m > 0.0);
        self.k_cat = k_cat;
        self.k_m = k_m;
    }

    /// Advance the radical inventory by `dt` seconds.
    ///
    /// Applies exponential decay based on each species' lifetime and
    /// SOD-catalyzed superoxide dismutation via Michaelis-Menten kinetics.
    pub fn advance(&self, inventory: &mut RadicalInventory, dt: f64) {
        for radical in inventory.iter_mut() {
            let decay_rate = 1.0 / radical.species.typical_lifetime();

            let extra_rate =
                if radical.species == RadicalSpecies::Superoxide && self.concentration > 0.0 {
                    self.sod_dismutation_rate(radical.count)
                } else {
                    0.0
                };

            let total_rate = decay_rate + extra_rate;
            let factor = (-total_rate * dt).exp();
            radical.count *= factor;
            radical.remaining_lifetime -= dt;
        }
    }

    /// Effective first-order rate constant for SOD-catalyzed superoxide
    /// dismutation (s⁻¹).
    ///
    /// At low [O₂⁻•] (well below K_m), the Michaelis-Menten rate
    /// simplifies to a pseudo-first-order form:
    ///
    ///   k_eff = (k_cat / K_m) × [SOD]
    ///
    /// Cu,Zn-SOD operates near the diffusion limit, with k_cat/K_m ≈
    /// 2×10⁹ M⁻¹s⁻¹. We use this second-order rate constant directly.
    fn sod_dismutation_rate(&self, _superoxide_count: f64) -> f64 {
        let k2 = self.k_cat / self.k_m; // M⁻¹s⁻¹
        k2 * self.concentration
    }

    /// Protection factor: ratio of oxidant survival without SOD to
    /// survival with SOD, at the given time.
    pub fn protection_factor(&self, dt: f64) -> f64 {
        if self.concentration <= 0.0 {
            return 1.0;
        }

        // Baseline superoxide lifetime
        let tau_base = RadicalSpecies::Superoxide.typical_lifetime();
        // Enhanced rate from SOD (pseudo-first-order (k_cat / K_m) * [SOD])
        let sod_rate = self.sod_dismutation_rate(0.0);
        let tau_sod = 1.0 / (1.0 / tau_base + sod_rate);

        let survival_no_sod = (-dt / tau_base).exp();
        let survival_with_sod = (-dt / tau_sod).exp();

        if survival_with_sod < 1e-30 {
            return f64::INFINITY;
        }
        survival_no_sod / survival_with_sod
    }
}

impl std::fmt::Display for RadicalKinetics {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== Radical Kinetics ===")?;
        writeln!(f, "SOD conc:  {:.2e} mol/L", self.concentration)?;
        writeln!(f, "SOD k_cat: {:.2e} s⁻¹", self.k_cat)?;
        writeln!(f, "SOD K_m:   {:.2e} mol/L", self.k_m)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn radical_species_properties() {
        assert!(RadicalSpecies::Hydroxyl.is_oxidant());
        assert!(RadicalSpecies::Superoxide.is_oxidant());
        assert!(!RadicalSpecies::HydratedElectron.is_oxidant());
        assert!(!RadicalSpecies::HydrogenAtom.is_oxidant());
        assert!(RadicalSpecies::Hydroxyl.diffusion_coefficient() > 0.0);
        assert!(RadicalSpecies::Hydroxyl.typical_lifetime() > 0.0);
    }

    #[test]
    fn species_display() {
        assert_eq!(format!("{}", RadicalSpecies::Hydroxyl), "•OH");
        assert_eq!(format!("{}", RadicalSpecies::Superoxide), "O₂⁻•");
    }

    #[test]
    fn water_radiolysis_basic() {
        let wr = WaterRadiolysis::new();
        let radicals = wr.generate_from_deposition(
            Vector3D::new(0.0, 0.0, 0.0),
            1000.0, // 1 keV
            1.0,    // low LET
        );

        assert!(!radicals.is_empty());

        // ~2.7 per 100 eV × 10 = ~27 •OH for 1000 eV
        let oh_count: f64 = radicals
            .iter()
            .filter(|r| r.species == RadicalSpecies::Hydroxyl)
            .map(|r| r.count)
            .sum();
        assert!(oh_count > 20.0 && oh_count < 30.0, "OH count: {oh_count}");
    }

    #[test]
    fn high_let_reduces_radical_yield() {
        let wr = WaterRadiolysis::new();

        let low_let = wr.generate_from_deposition(
            Vector3D::zero(),
            1000.0,
            1.0, // 1 keV/µm
        );
        let high_let = wr.generate_from_deposition(
            Vector3D::zero(),
            1000.0,
            200.0, // 200 keV/µm (heavy ion)
        );

        let oh_low: f64 = low_let
            .iter()
            .filter(|r| r.species == RadicalSpecies::Hydroxyl)
            .map(|r| r.count)
            .sum();
        let oh_high: f64 = high_let
            .iter()
            .filter(|r| r.species == RadicalSpecies::Hydroxyl)
            .map(|r| r.count)
            .sum();

        assert!(oh_high < oh_low, "High LET should suppress •OH yield");
    }

    #[test]
    fn high_let_increases_h2o2() {
        let wr = WaterRadiolysis::new();

        let low_let = wr.generate_from_deposition(Vector3D::zero(), 1000.0, 1.0);
        let high_let = wr.generate_from_deposition(Vector3D::zero(), 1000.0, 200.0);

        let h2o2_low: f64 = low_let
            .iter()
            .filter(|r| r.species == RadicalSpecies::HydrogenPeroxide)
            .map(|r| r.count)
            .sum();
        let h2o2_high: f64 = high_let
            .iter()
            .filter(|r| r.species == RadicalSpecies::HydrogenPeroxide)
            .map(|r| r.count)
            .sum();

        assert!(h2o2_high > h2o2_low, "High LET should enhance H₂O₂ yield");
    }

    #[test]
    fn zero_energy_no_radicals() {
        let wr = WaterRadiolysis::new();
        let radicals = wr.generate_from_deposition(Vector3D::zero(), 0.0, 1.0);
        assert!(radicals.is_empty());
    }

    #[test]
    fn oxygen_affects_superoxide() {
        let mut wr_aerobic = WaterRadiolysis::new();
        wr_aerobic.set_oxygen_concentration(2.5e-4);

        let mut wr_anoxic = WaterRadiolysis::new();
        wr_anoxic.set_oxygen_concentration(0.0);

        let aerobic = wr_aerobic.generate_from_deposition(Vector3D::zero(), 1000.0, 1.0);
        let anoxic = wr_anoxic.generate_from_deposition(Vector3D::zero(), 1000.0, 1.0);

        let o2_aerobic: f64 = aerobic
            .iter()
            .filter(|r| r.species == RadicalSpecies::Superoxide)
            .map(|r| r.count)
            .sum();
        let o2_anoxic: f64 = anoxic
            .iter()
            .filter(|r| r.species == RadicalSpecies::Superoxide)
            .map(|r| r.count)
            .sum();

        assert!(o2_aerobic > o2_anoxic, "Aerobic should produce more O₂⁻•");
    }

    #[test]
    fn inventory_tracking() {
        let mut inv = RadicalInventory::new();
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Hydroxyl,
            position: Vector3D::new(1.0, 2.0, 3.0),
            count: 10.0,
            remaining_lifetime: 1e-9,
        });
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Superoxide,
            position: Vector3D::new(4.0, 5.0, 6.0),
            count: 5.0,
            remaining_lifetime: 1e-6,
        });

        assert_eq!(inv.num_sites(), 2);
        assert_relative_eq!(inv.total_count(RadicalSpecies::Hydroxyl), 10.0);
        assert_relative_eq!(inv.total_count(RadicalSpecies::Superoxide), 5.0);
        assert_relative_eq!(inv.total_oxidants(), 15.0);
    }

    #[test]
    fn inventory_supports_borrowed_iteration() {
        let mut inventory = RadicalInventory::new();
        inventory.add(LocalizedRadical {
            species: RadicalSpecies::Hydroxyl,
            position: Vector3D::zero(),
            count: 2.0,
            remaining_lifetime: 1e-9,
        });
        assert_eq!((&inventory).into_iter().count(), 1);
        for radical in &mut inventory {
            radical.count *= 2.0;
        }
        assert_relative_eq!(inventory.total_count(RadicalSpecies::Hydroxyl), 4.0);
    }

    #[test]
    fn inventory_within_radius() {
        let mut inv = RadicalInventory::new();
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Hydroxyl,
            position: Vector3D::new(0.0, 0.0, 0.0),
            count: 1.0,
            remaining_lifetime: 1e-9,
        });
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Hydroxyl,
            position: Vector3D::new(100.0, 0.0, 0.0),
            count: 1.0,
            remaining_lifetime: 1e-9,
        });

        let nearby = inv.within_radius(&Vector3D::new(0.0, 0.0, 0.0), 5.0);
        assert_eq!(nearby.len(), 1);
    }

    #[test]
    fn kinetics_decay() {
        let kinetics = RadicalKinetics::new();
        let mut inv = RadicalInventory::new();
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Hydroxyl,
            position: Vector3D::zero(),
            count: 100.0,
            remaining_lifetime: 1e-9,
        });

        // Advance by 10 lifetimes
        kinetics.advance(&mut inv, 10.0 * 1e-9);

        let remaining = inv.total_count(RadicalSpecies::Hydroxyl);
        assert!(remaining < 1.0, "Should be nearly zero after 10 lifetimes, got {remaining}");
    }

    #[test]
    fn sod_accelerates_superoxide_removal() {
        let no_sod = RadicalKinetics::new();
        let with_sod = RadicalKinetics::with_sod(1.0e-6); // 1 µM SOD

        let mut inv_no = RadicalInventory::new();
        inv_no.add(LocalizedRadical {
            species: RadicalSpecies::Superoxide,
            position: Vector3D::zero(),
            count: 100.0,
            remaining_lifetime: 1e-3,
        });

        let mut inv_sod = RadicalInventory::new();
        inv_sod.add(LocalizedRadical {
            species: RadicalSpecies::Superoxide,
            position: Vector3D::zero(),
            count: 100.0,
            remaining_lifetime: 1e-3,
        });

        let dt = 1e-4; // 100 µs — long enough for SOD effect to show
        no_sod.advance(&mut inv_no, dt);
        with_sod.advance(&mut inv_sod, dt);

        let remaining_no = inv_no.total_count(RadicalSpecies::Superoxide);
        let remaining_sod = inv_sod.total_count(RadicalSpecies::Superoxide);

        assert!(
            remaining_sod < remaining_no,
            "SOD should reduce O₂⁻• faster: no_sod={remaining_no:.2}, with_sod={remaining_sod:.2}"
        );
    }

    #[test]
    fn protection_factor_increases_with_sod() {
        let no_sod = RadicalKinetics::new();
        let with_sod = RadicalKinetics::with_sod(1.0e-6);

        let pf_none = no_sod.protection_factor(1e-6);
        let pf_sod = with_sod.protection_factor(1e-6);

        assert_relative_eq!(pf_none, 1.0);
        assert!(pf_sod > 1.0, "Protection factor should be > 1 with SOD");

        // Verify protection_factor(dt) matches actual superoxide survival ratio from advance()
        let dt = 1e-4;
        let mut inv_no = RadicalInventory::new();
        inv_no.add(LocalizedRadical {
            species: RadicalSpecies::Superoxide,
            position: Vector3D::zero(),
            count: 100.0,
            remaining_lifetime: 1e-3,
        });
        let mut inv_sod = RadicalInventory::new();
        inv_sod.add(LocalizedRadical {
            species: RadicalSpecies::Superoxide,
            position: Vector3D::zero(),
            count: 100.0,
            remaining_lifetime: 1e-3,
        });
        no_sod.advance(&mut inv_no, dt);
        with_sod.advance(&mut inv_sod, dt);
        let actual_ratio = inv_no.total_count(RadicalSpecies::Superoxide)
            / inv_sod.total_count(RadicalSpecies::Superoxide);
        assert_relative_eq!(with_sod.protection_factor(dt), actual_ratio, epsilon = 1e-10);
    }

    #[test]
    fn inventory_prune() {
        let mut inv = RadicalInventory::new();
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Hydroxyl,
            position: Vector3D::zero(),
            count: 0.001,
            remaining_lifetime: 0.0,
        });
        inv.add(LocalizedRadical {
            species: RadicalSpecies::Superoxide,
            position: Vector3D::zero(),
            count: 50.0,
            remaining_lifetime: 1e-6,
        });

        inv.prune(0.01);
        assert_eq!(inv.num_sites(), 1);
    }

    #[test]
    fn generate_from_track() {
        use super::super::track::{RadiationParticle, TrackGenerator};

        let gen = TrackGenerator::new(30.0);
        let particle = RadiationParticle::Proton { energy_mev: 5.0 };
        let track =
            gen.generate(particle, Vector3D::new(0.0, 15.0, 15.0), Vector3D::new(1.0, 0.0, 0.0));

        let wr = WaterRadiolysis::new();
        let inventory = wr.generate_from_track(&track);

        assert!(inventory.num_sites() > 0);
        assert!(inventory.total_count(RadicalSpecies::Hydroxyl) > 0.0);
    }

    #[test]
    fn inventory_display() {
        let inv = RadicalInventory::new();
        let s = format!("{inv}");
        assert!(s.contains("Radical Inventory"));
    }

    #[test]
    fn kinetics_display() {
        let k = RadicalKinetics::with_sod(1.0e-6);
        let s = format!("{k}");
        assert!(s.contains("SOD conc"));
    }
}
