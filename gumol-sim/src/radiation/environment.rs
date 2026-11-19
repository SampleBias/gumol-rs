// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Space radiation environment models.
//!
//! The space radiation environment outside the Earth's magnetosphere
//! consists of three principal components:
//!
//! 1. **Galactic Cosmic Rays (GCR)** -- a roughly constant background of
//!    fully ionized nuclei from H to Fe, with peak fluxes around
//!    0.1-1 GeV/nucleon.
//! 2. **Solar Particle Events (SPE)** -- sporadic bursts of protons and
//!    heavier ions accelerated by solar flares and coronal mass ejections.
//! 3. **Trapped belt particles** -- protons and electrons confined in
//!    Earth's Van Allen belts (relevant for LEO missions).
//!
//! This module provides:
//!
//! - [`EnergySpectrum`] -- Tabulated or power-law differential flux.
//! - [`SpaceRadiationEnvironment`] -- Combined GCR + SPE + trapped belt
//!   environment with dose-rate estimation and stochastic event sampling.
//! - Pre-built environments: [`deep_space_gcr`], [`leo_trapped`],
//!   [`solar_maximum`], [`mars_surface`].

use log::info;

use super::track::RadiationParticle;

// ───────────────────────────────── spectrum ────────────────────────────────

/// Differential energy spectrum representation.
///
/// Stores flux as a function of energy, using either a power-law model or
/// tabulated (energy, flux) pairs with linear interpolation.
#[derive(Debug, Clone)]
pub enum EnergySpectrum {
    /// Power-law: $\phi(E) = A \, E^{-\gamma}$ with a low-energy cutoff.
    PowerLaw {
        /// Normalization constant (particles / cm² / s / MeV).
        amplitude: f64,
        /// Spectral index (positive; typically 2-3 for GCR).
        spectral_index: f64,
        /// Minimum energy (MeV).
        e_min: f64,
        /// Maximum energy (MeV).
        e_max: f64,
    },
    /// Tabulated (energy_MeV, flux) pairs sorted by energy.
    /// Flux in particles / cm² / s / MeV.
    Tabulated {
        /// Energies in MeV, strictly increasing.
        energies: Vec<f64>,
        /// Differential flux at each energy.
        fluxes: Vec<f64>,
    },
}

impl EnergySpectrum {
    /// Differential flux at a given energy (particles / cm² / s / MeV).
    pub fn flux_at(&self, energy_mev: f64) -> f64 {
        match self {
            EnergySpectrum::PowerLaw {
                amplitude,
                spectral_index,
                e_min,
                e_max,
            } => {
                if energy_mev < *e_min || energy_mev > *e_max {
                    return 0.0;
                }
                amplitude * energy_mev.powf(-spectral_index)
            }
            EnergySpectrum::Tabulated { energies, fluxes } => {
                if energies.is_empty() {
                    return 0.0;
                }
                if energy_mev <= energies[0] {
                    return fluxes[0];
                }
                if energy_mev >= *energies.last().unwrap() {
                    return *fluxes.last().unwrap();
                }
                // Linear interpolation
                let idx = energies.partition_point(|&e| e < energy_mev).saturating_sub(1);
                let e0 = energies[idx];
                let e1 = energies[idx + 1];
                let de = e1 - e0;
                if de.abs() < 1e-30 {
                    return fluxes[idx];
                }
                let t = (energy_mev - e0) / de;
                fluxes[idx] * (1.0 - t) + fluxes[idx + 1] * t
            }
        }
    }

    /// Integrated flux over the entire spectrum (particles / cm² / s).
    pub fn total_flux(&self) -> f64 {
        match self {
            EnergySpectrum::PowerLaw {
                amplitude,
                spectral_index,
                e_min,
                e_max,
            } => {
                let g = *spectral_index;
                if (g - 1.0).abs() < 1e-10 {
                    amplitude * (e_max.ln() - e_min.ln())
                } else {
                    let exp = 1.0 - g;
                    amplitude / exp * (e_max.powf(exp) - e_min.powf(exp))
                }
            }
            EnergySpectrum::Tabulated { energies, fluxes } => {
                if energies.len() < 2 {
                    return 0.0;
                }
                let mut total = 0.0;
                for i in 0..energies.len() - 1 {
                    let de = energies[i + 1] - energies[i];
                    total += 0.5 * (fluxes[i] + fluxes[i + 1]) * de;
                }
                total
            }
        }
    }

    /// Sample a representative energy from the spectrum by inverse-CDF.
    ///
    /// `u` is a uniform random number in [0, 1).  For power-law spectra
    /// this is exact; for tabulated spectra it uses linear interpolation
    /// of the CDF.
    pub fn sample_energy(&self, u: f64) -> f64 {
        let u = u.clamp(0.0, 1.0 - 1e-15);
        match self {
            EnergySpectrum::PowerLaw {
                spectral_index,
                e_min,
                e_max,
                ..
            } => {
                let g = *spectral_index;
                if (g - 1.0).abs() < 1e-10 {
                    (e_min.ln() + u * (e_max.ln() - e_min.ln())).exp()
                } else {
                    let exp = 1.0 - g;
                    let val = e_min.powf(exp) + u * (e_max.powf(exp) - e_min.powf(exp));
                    val.powf(1.0 / exp)
                }
            }
            EnergySpectrum::Tabulated { energies, fluxes } => {
                if energies.len() < 2 {
                    return energies.first().copied().unwrap_or(0.0);
                }
                // Build CDF
                let mut cdf = Vec::with_capacity(energies.len());
                cdf.push(0.0);
                for i in 0..energies.len() - 1 {
                    let de = energies[i + 1] - energies[i];
                    let area = 0.5 * (fluxes[i] + fluxes[i + 1]) * de;
                    cdf.push(cdf[i] + area);
                }
                let total = *cdf.last().unwrap();
                if total < 1e-30 {
                    return energies[0];
                }
                let target = u * total;
                let idx = cdf.partition_point(|&c| c < target).saturating_sub(1);
                let idx = idx.min(energies.len() - 2);
                let frac = if (cdf[idx + 1] - cdf[idx]).abs() < 1e-30 {
                    0.0
                } else {
                    (target - cdf[idx]) / (cdf[idx + 1] - cdf[idx])
                };
                energies[idx] + frac * (energies[idx + 1] - energies[idx])
            }
        }
    }
}

// ───────────────────────────── radiation component ────────────────────────

/// A single component of a radiation environment (e.g. GCR protons).
#[derive(Debug, Clone)]
pub struct RadiationComponent {
    /// Human-readable label.
    pub name: String,
    /// The particle type template (energy will be overridden by spectrum).
    pub particle_template: RadiationParticle,
    /// Energy spectrum.
    pub spectrum: EnergySpectrum,
    /// Relative weight when sampling events (unnormalized).
    pub weight: f64,
}

impl RadiationComponent {
    /// Instantiate a particle at a given energy from this component.
    pub fn particle_at(&self, energy_mev: f64) -> RadiationParticle {
        match self.particle_template {
            RadiationParticle::Proton { .. } => RadiationParticle::Proton { energy_mev },
            RadiationParticle::Alpha { .. } => RadiationParticle::Alpha { energy_mev },
            RadiationParticle::Gamma { .. } => RadiationParticle::Gamma { energy_mev },
            RadiationParticle::HeavyIon {
                atomic_number,
                mass_number,
                ..
            } => RadiationParticle::HeavyIon {
                atomic_number,
                mass_number,
                energy_mev,
            },
            RadiationParticle::Electron { .. } => RadiationParticle::Electron { energy_mev },
        }
    }
}

// ───────────────────────────── environment ─────────────────────────────────

/// Composite space radiation environment.
///
/// Combines multiple [`RadiationComponent`]s (GCR, SPE, trapped belt) with
/// their spectra and relative weights. Provides dose-rate estimation and
/// stochastic event sampling.
///
/// # Example
///
/// ```ignore
/// use gumol_sim::radiation::environment::{SpaceRadiationEnvironment, deep_space_gcr};
///
/// let env = deep_space_gcr();
/// println!("Dose rate: {:.4} Gy/day", env.estimated_dose_rate_gy_per_day());
///
/// // Sample a radiation event (uniform random numbers)
/// let (particle, u) = env.sample_event(0.3, 0.7);
/// ```
pub struct SpaceRadiationEnvironment {
    /// Label for the environment.
    pub name: String,
    /// All radiation components.
    pub components: Vec<RadiationComponent>,
    /// Estimated omnidirectional dose rate (Gy/day) -- cached or computed.
    dose_rate_gy_per_day: f64,
}

impl SpaceRadiationEnvironment {
    /// Create an empty environment.
    pub fn new(name: &str) -> SpaceRadiationEnvironment {
        SpaceRadiationEnvironment {
            name: name.to_string(),
            components: Vec::new(),
            dose_rate_gy_per_day: 0.0,
        }
    }

    /// Add a radiation component.
    pub fn add_component(&mut self, component: RadiationComponent) {
        self.components.push(component);
    }

    /// Set the dose rate explicitly (e.g. from experimental data).
    pub fn set_dose_rate(&mut self, gy_per_day: f64) {
        self.dose_rate_gy_per_day = gy_per_day;
    }

    /// Estimated dose rate in Gy/day.
    ///
    /// If set explicitly, returns that value. Otherwise estimates from
    /// component spectra using LET-weighted flux integration.
    pub fn estimated_dose_rate_gy_per_day(&self) -> f64 {
        if self.dose_rate_gy_per_day > 0.0 {
            return self.dose_rate_gy_per_day;
        }
        self.compute_dose_rate()
    }

    /// Compute dose rate from component spectra.
    ///
    /// Dose = Σ_components ∫ Φ(E) · LET(E) · dE   (simplified).
    /// Actual calculation uses a 20-point numerical quadrature per component.
    fn compute_dose_rate(&self) -> f64 {
        let mut total_dose = 0.0;

        for comp in &self.components {
            let spectrum = &comp.spectrum;
            let (e_min, e_max) = spectrum_bounds(spectrum);
            if e_max <= e_min {
                continue;
            }

            // Log-spaced quadrature (20 points)
            let n_points = 20;
            let log_min = e_min.ln();
            let log_max = e_max.ln();
            let d_log = (log_max - log_min) / f64::from(n_points);

            for i in 0..n_points {
                let e = (log_min + (f64::from(i) + 0.5) * d_log).exp();
                let flux = spectrum.flux_at(e); // particles/cm²/s/MeV
                let particle = comp.particle_at(e);
                let let_val = particle.estimated_let_kev_per_um(); // keV/µm

                // Dose contribution:
                // dD = Φ(E) · LET(E) · dE
                // Units: (1/cm²/s/MeV) * (keV/µm) * MeV
                // → keV / (cm² · s · µm)
                // → convert to Gy/day
                let de = e * d_log; // dE at this point (log spacing)
                total_dose += flux * let_val * de;
            }
        }

        // Convert: keV/(cm²·s·µm) → Gy/day
        // 1 keV = 1.602e-16 J
        // 1 µm = 1e-4 cm; so keV/µm = 1.602e-16 / 1e-4 = 1.602e-12 J/cm
        // Dose in Gy = energy / mass; for 1 cm² cross-section of water (ρ=1):
        //   mass per cm depth = 1 g = 1e-3 kg
        //   Gy = J/kg = (flux * LET) * 1.602e-12 / 1e-3 = flux*LET * 1.602e-9
        // Per second → per day: × 86400
        total_dose * 1.602e-9 * 86400.0
    }

    /// Sample a radiation event using two uniform random numbers.
    ///
    /// Returns the sampled [`RadiationParticle`] with an energy drawn from
    /// the component spectra, weighted by relative flux.
    ///
    /// - `u_component` ∈ [0, 1): selects which component fires.
    /// - `u_energy` ∈ [0, 1): selects the energy from that component's spectrum.
    pub fn sample_event(&self, u_component: f64, u_energy: f64) -> Option<RadiationParticle> {
        if self.components.is_empty() {
            return None;
        }

        // Build cumulative weight distribution
        let total_weight: f64 = self.components.iter().map(|c| c.weight).sum();
        if total_weight < 1e-30 {
            return None;
        }

        let target = u_component.clamp(0.0, 1.0 - 1e-15) * total_weight;
        let mut cumulative = 0.0;
        for comp in &self.components {
            cumulative += comp.weight;
            if cumulative >= target {
                let energy = comp.spectrum.sample_energy(u_energy);
                return Some(comp.particle_at(energy));
            }
        }

        // Fallback to last component
        let last = self.components.last().unwrap();
        let energy = last.spectrum.sample_energy(u_energy);
        Some(last.particle_at(energy))
    }

    /// Number of radiation components.
    pub fn num_components(&self) -> usize {
        self.components.len()
    }

    /// Mean time between events (seconds) for a given cross-sectional
    /// area (cm²), based on total integrated flux.
    pub fn mean_event_interval(&self, cross_section_cm2: f64) -> f64 {
        let total_flux: f64 =
            self.components.iter().map(|c| c.spectrum.total_flux() * c.weight).sum();
        if total_flux * cross_section_cm2 < 1e-30 {
            return f64::INFINITY;
        }
        1.0 / (total_flux * cross_section_cm2)
    }
}

impl std::fmt::Display for SpaceRadiationEnvironment {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== Space Radiation Environment: {} ===", self.name)?;
        writeln!(f, "Components: {}", self.components.len())?;
        for comp in &self.components {
            writeln!(
                f,
                "  - {} (weight={:.2}, flux={:.3e} /cm²/s)",
                comp.name,
                comp.weight,
                comp.spectrum.total_flux()
            )?;
        }
        writeln!(f, "Est. dose rate: {:.4} Gy/day", self.estimated_dose_rate_gy_per_day())?;
        Ok(())
    }
}

// ───────────────────────────── preset environments ────────────────────────

/// Deep-space GCR environment (solar minimum, unshielded).
///
/// **Schematic** representation of galactic cosmic ray fluxes at ~1 AU
/// outside the magnetosphere during solar minimum. Component spectra follow
/// power-law forms inspired by the Badhwar–O'Neill GCR model (Adv. Space
/// Res. 1988) but are **not** tabulated BO'N fits — use for order-of-magnitude
/// exploration only. Dose rate ≈ 0.5–1.0 mGy/day (Cucinotta et al., 2010).
pub fn deep_space_gcr() -> SpaceRadiationEnvironment {
    let mut env = SpaceRadiationEnvironment::new("Deep Space GCR (solar min)");

    // GCR protons (~87% of GCR)
    env.add_component(RadiationComponent {
        name: "GCR protons".to_string(),
        particle_template: RadiationParticle::Proton { energy_mev: 0.0 },
        spectrum: EnergySpectrum::PowerLaw {
            amplitude: 2.0e4,
            spectral_index: 2.7,
            e_min: 10.0,
            e_max: 1.0e5,
        },
        weight: 0.87,
    });

    // GCR alpha (~12%)
    env.add_component(RadiationComponent {
        name: "GCR alpha".to_string(),
        particle_template: RadiationParticle::Alpha { energy_mev: 0.0 },
        spectrum: EnergySpectrum::PowerLaw {
            amplitude: 1.5e3,
            spectral_index: 2.6,
            e_min: 40.0,
            e_max: 4.0e5,
        },
        weight: 0.12,
    });

    // GCR heavy ions (C, O, Fe — represented by Fe as worst case) ~1%
    env.add_component(RadiationComponent {
        name: "GCR Fe-56".to_string(),
        particle_template: RadiationParticle::HeavyIon {
            atomic_number: 26,
            mass_number: 56,
            energy_mev: 0.0,
        },
        spectrum: EnergySpectrum::PowerLaw {
            amplitude: 5.0,
            spectral_index: 2.5,
            e_min: 100.0,
            e_max: 1.0e5,
        },
        weight: 0.01,
    });

    env.set_dose_rate(0.5e-3); // ~0.5 mGy/day typical GCR
    info!("Created deep-space GCR environment");
    env
}

/// Low-Earth orbit trapped belt environment (ISS-like, ~400 km altitude).
///
/// **Schematic** trapped proton and electron spectra for LEO missions.
/// Tabulated flux shapes are loosely based on AP-8 / AE-8 belt models
/// (Sawyer & Vette, 1976) but are not validated against current IGRF
/// geomagnetic conditions. Dose rate ≈ 0.3–0.5 mGy/day inside ISS
/// shielding (Cucinotta et al., 2005).
pub fn leo_trapped() -> SpaceRadiationEnvironment {
    let mut env = SpaceRadiationEnvironment::new("LEO Trapped Belt (~400 km)");

    // Trapped protons (SAA)
    env.add_component(RadiationComponent {
        name: "Trapped protons".to_string(),
        particle_template: RadiationParticle::Proton { energy_mev: 0.0 },
        spectrum: EnergySpectrum::Tabulated {
            energies: vec![1.0, 10.0, 50.0, 100.0, 200.0, 400.0],
            fluxes: vec![1.0e5, 5.0e3, 2.0e2, 2.0e1, 1.0, 0.01],
        },
        weight: 0.85,
    });

    // Trapped electrons
    env.add_component(RadiationComponent {
        name: "Trapped electrons".to_string(),
        particle_template: RadiationParticle::Electron { energy_mev: 0.0 },
        spectrum: EnergySpectrum::Tabulated {
            energies: vec![0.1, 0.5, 1.0, 3.0, 7.0],
            fluxes: vec![1.0e6, 1.0e4, 1.0e3, 1.0e1, 0.1],
        },
        weight: 0.15,
    });

    env.set_dose_rate(0.3e-3);
    info!("Created LEO trapped belt environment");
    env
}

/// Solar maximum environment with enhanced SPE probability.
///
/// **Schematic** combination of solar-modulated GCR (reduced flux) and a
/// large solar particle event (SPE) proton component. SPE tabulation is a
/// simplified Band-function shape inspired by ESP/PSYCHIC event statistics
/// (Xapsos et al., 2013) — not a specific historical flare. Peak SPE dose
/// rates can reach 10–100 mGy/hour during major events.
pub fn solar_maximum() -> SpaceRadiationEnvironment {
    let mut env = SpaceRadiationEnvironment::new("Solar Maximum (with SPE)");

    // Reduced GCR protons during solar max
    env.add_component(RadiationComponent {
        name: "GCR protons (solar max)".to_string(),
        particle_template: RadiationParticle::Proton { energy_mev: 0.0 },
        spectrum: EnergySpectrum::PowerLaw {
            amplitude: 8.0e3,
            spectral_index: 2.8,
            e_min: 10.0,
            e_max: 1.0e5,
        },
        weight: 0.30,
    });

    // SPE protons (Band function approximation)
    env.add_component(RadiationComponent {
        name: "SPE protons".to_string(),
        particle_template: RadiationParticle::Proton { energy_mev: 0.0 },
        spectrum: EnergySpectrum::Tabulated {
            energies: vec![1.0, 10.0, 30.0, 60.0, 100.0, 200.0, 500.0],
            fluxes: vec![1.0e8, 1.0e6, 1.0e5, 1.0e4, 1.0e3, 1.0e1, 0.01],
        },
        weight: 0.70,
    });

    env.set_dose_rate(50.0e-3); // ~50 mGy/day during major SPE
    info!("Created solar maximum environment");
    env
}

/// Mars surface radiation environment.
///
/// **Literature-informed schematic** based on MSL/RAD measurements
/// (Hassler et al., Science 2014): attenuated GCR protons through ~20 g/cm²
/// CO₂ atmosphere plus secondary gamma from atmospheric interactions.
/// Dose rate ≈ 0.24 mGy/day (MSL/RAD cruise+surface average).
pub fn mars_surface() -> SpaceRadiationEnvironment {
    let mut env = SpaceRadiationEnvironment::new("Mars Surface");

    // Attenuated GCR protons
    env.add_component(RadiationComponent {
        name: "GCR protons (Mars)".to_string(),
        particle_template: RadiationParticle::Proton { energy_mev: 0.0 },
        spectrum: EnergySpectrum::PowerLaw {
            amplitude: 1.0e4,
            spectral_index: 2.8,
            e_min: 50.0,
            e_max: 1.0e5,
        },
        weight: 0.60,
    });

    // Secondary gamma (atmospheric interactions)
    env.add_component(RadiationComponent {
        name: "Secondary gamma".to_string(),
        particle_template: RadiationParticle::Gamma { energy_mev: 0.0 },
        spectrum: EnergySpectrum::PowerLaw {
            amplitude: 5.0e2,
            spectral_index: 2.0,
            e_min: 0.1,
            e_max: 10.0,
        },
        weight: 0.40,
    });

    env.set_dose_rate(0.24e-3); // MSL/RAD measurement
    info!("Created Mars surface environment");
    env
}

// ─────────────────────────────── helpers ───────────────────────────────────

/// Extract energy bounds from a spectrum.
fn spectrum_bounds(spectrum: &EnergySpectrum) -> (f64, f64) {
    match spectrum {
        EnergySpectrum::PowerLaw { e_min, e_max, .. } => (*e_min, *e_max),
        EnergySpectrum::Tabulated { energies, .. } => {
            if energies.is_empty() {
                (0.0, 0.0)
            } else {
                (energies[0], *energies.last().unwrap())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn power_law_flux() {
        let s = EnergySpectrum::PowerLaw {
            amplitude: 1000.0,
            spectral_index: 2.0,
            e_min: 1.0,
            e_max: 1000.0,
        };
        assert_relative_eq!(s.flux_at(10.0), 1000.0 / 100.0, epsilon = 1e-10);
        assert_relative_eq!(s.flux_at(0.5), 0.0); // below e_min
    }

    #[test]
    fn tabulated_interpolation() {
        let s = EnergySpectrum::Tabulated {
            energies: vec![1.0, 10.0, 100.0],
            fluxes: vec![100.0, 10.0, 1.0],
        };
        // At node
        assert_relative_eq!(s.flux_at(10.0), 10.0, epsilon = 1e-10);
        // Midpoint interpolation between 1.0→10.0
        let mid = s.flux_at(5.5);
        assert!(mid > 10.0 && mid < 100.0);
    }

    #[test]
    fn total_flux_power_law() {
        let s = EnergySpectrum::PowerLaw {
            amplitude: 1.0,
            spectral_index: 2.0,
            e_min: 1.0,
            e_max: 100.0,
        };
        let flux = s.total_flux();
        // ∫ E^-2 dE from 1 to 100 = 1 - 0.01 = 0.99
        assert_relative_eq!(flux, 0.99, epsilon = 1e-10);
    }

    #[test]
    fn total_flux_tabulated() {
        let s = EnergySpectrum::Tabulated {
            energies: vec![0.0, 10.0],
            fluxes: vec![1.0, 1.0],
        };
        // Rectangle: 1.0 * 10.0
        assert_relative_eq!(s.total_flux(), 10.0, epsilon = 1e-10);
    }

    #[test]
    fn sample_energy_power_law_bounds() {
        let s = EnergySpectrum::PowerLaw {
            amplitude: 1.0,
            spectral_index: 2.0,
            e_min: 10.0,
            e_max: 1000.0,
        };
        let e_low = s.sample_energy(0.0);
        let e_high = s.sample_energy(0.999);
        assert!(e_low >= 10.0 - 0.01);
        assert!(e_high <= 1000.0 + 0.01);
        assert!(e_high > e_low);
    }

    #[test]
    fn sample_energy_tabulated() {
        let s = EnergySpectrum::Tabulated {
            energies: vec![1.0, 10.0, 100.0],
            fluxes: vec![10.0, 10.0, 10.0],
        };
        let e = s.sample_energy(0.5);
        assert!((1.0..=100.0).contains(&e));
    }

    #[test]
    fn deep_space_gcr_valid() {
        let env = deep_space_gcr();
        assert_eq!(env.num_components(), 3);
        assert!(env.estimated_dose_rate_gy_per_day() > 0.0);
        assert!(env.name.contains("Deep Space"));
    }

    #[test]
    fn leo_valid() {
        let env = leo_trapped();
        assert_eq!(env.num_components(), 2);
        assert!(env.estimated_dose_rate_gy_per_day() > 0.0);
    }

    #[test]
    fn solar_max_valid() {
        let env = solar_maximum();
        assert_eq!(env.num_components(), 2);
        // SPE dose rate should be higher than GCR
        assert!(
            env.estimated_dose_rate_gy_per_day()
                > deep_space_gcr().estimated_dose_rate_gy_per_day()
        );
    }

    #[test]
    fn mars_valid() {
        let env = mars_surface();
        assert_eq!(env.num_components(), 2);
        assert!(env.estimated_dose_rate_gy_per_day() > 0.0);
    }

    #[test]
    fn sample_event_returns_particle() {
        let env = deep_space_gcr();
        let result = env.sample_event(0.5, 0.5);
        assert!(result.is_some());
        let p = result.unwrap();
        assert!(p.energy_mev() > 0.0);
    }

    #[test]
    fn sample_event_component_selection() {
        let env = deep_space_gcr();
        // u_component=0.0 should select first component (GCR protons)
        let p = env.sample_event(0.0, 0.5).unwrap();
        assert!(matches!(p, RadiationParticle::Proton { .. }));

        // u_component close to 1.0 should select last component (Fe)
        let p = env.sample_event(0.999, 0.5).unwrap();
        assert!(matches!(p, RadiationParticle::HeavyIon { .. }));
    }

    #[test]
    fn empty_environment() {
        let env = SpaceRadiationEnvironment::new("Empty");
        assert_eq!(env.num_components(), 0);
        assert!(env.sample_event(0.5, 0.5).is_none());
        assert_eq!(env.mean_event_interval(1.0), f64::INFINITY);
    }

    #[test]
    fn environment_display() {
        let env = deep_space_gcr();
        let s = format!("{env}");
        assert!(s.contains("Deep Space"));
        assert!(s.contains("GCR protons"));
    }

    #[test]
    fn all_presets_sample_positive_flux_and_energy() {
        let presets: [(&str, SpaceRadiationEnvironment); 4] = [
            ("gcr", deep_space_gcr()),
            ("leo", leo_trapped()),
            ("spe", solar_maximum()),
            ("mars", mars_surface()),
        ];

        for (name, env) in &presets {
            assert!(env.num_components() > 0, "{name}: no components");
            for comp in &env.components {
                let flux = comp.spectrum.total_flux();
                assert!(flux > 0.0, "{name}/{}: flux={flux}", comp.name);
            }

            for i in 0..20 {
                let u_c = (f64::from(i) + 0.5) / 20.0;
                let u_e = (f64::from(i) * 0.37 + 0.1) % 1.0;
                let particle = env
                    .sample_event(u_c, u_e)
                    .unwrap_or_else(|| panic!("{name}: sample_event returned None"));
                assert!(
                    particle.energy_mev() > 0.0,
                    "{name}: sampled energy={}",
                    particle.energy_mev()
                );
            }
        }
    }

    #[test]
    fn component_particle_at() {
        let comp = RadiationComponent {
            name: "test".to_string(),
            particle_template: RadiationParticle::Alpha { energy_mev: 0.0 },
            spectrum: EnergySpectrum::PowerLaw {
                amplitude: 1.0,
                spectral_index: 2.0,
                e_min: 1.0,
                e_max: 100.0,
            },
            weight: 1.0,
        };
        let p = comp.particle_at(42.0);
        assert!(
            matches!(p, RadiationParticle::Alpha { energy_mev } if (energy_mev - 42.0).abs() < 1e-10)
        );
    }
}
