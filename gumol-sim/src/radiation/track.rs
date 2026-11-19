// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Radiation particle types and track structure modeling.
//!
//! When ionizing radiation traverses matter it follows a stochastic path,
//! depositing energy along a *track*. The energy deposited per unit path
//! length is characterized by the Linear Energy Transfer (LET). This module
//! provides:
//!
//! - [`RadiationParticle`] -- Enum of primary radiation types with their
//!   physical parameters (energy, charge, mass number).
//! - [`RadiationTrack`] -- A discretized 3-D trajectory through the
//!   simulation volume, carrying per-segment LET and deposited energy.
//! - [`TrackGenerator`] -- Builds a [`RadiationTrack`] for a given particle
//!   and target material using the Bethe-Bloch stopping power model.
//!
//! Tracks feed into the cascade system: at each energy deposition point a
//! PKA can be spawned with [`super::PKAInjection`].
//!
//! # Valid energy range
//!
//! The Bethe-Bloch implementation uses the relativistic form (β, γ) and is
//! intended for **charged particles** in the approximate range **0.01 MeV –
//! 10 GeV** per nucleon. Below ~10 keV, stopping power rises rapidly and
//! this simplified model is unreliable; above ~10 GeV/nucleon, radiative
//! losses (bremsstrahlung, pair production for electrons) are not included.
//! Non-physical inputs (negative energy, zero mass) return zero LET.

use gumol_core::{System, Vector3D};
use log::info;

// ───────────────────────────────── particle types ──────────────────────────

/// Classification of ionizing radiation particles.
///
/// Each variant carries the kinetic energy in MeV and, where applicable,
/// additional physical parameters needed for stopping power calculations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RadiationParticle {
    /// Proton (Z=1, A=1).
    Proton {
        /// Kinetic energy in MeV.
        energy_mev: f64,
    },
    /// Alpha particle / He-4 nucleus (Z=2, A=4).
    Alpha {
        /// Kinetic energy in MeV.
        energy_mev: f64,
    },
    /// Gamma-ray photon (uncharged).
    Gamma {
        /// Photon energy in MeV.
        energy_mev: f64,
    },
    /// Heavy ion with arbitrary Z and A.
    HeavyIon {
        /// Atomic number.
        atomic_number: u32,
        /// Mass number.
        mass_number: u32,
        /// Kinetic energy in MeV.
        energy_mev: f64,
    },
    /// Electron (beta radiation).
    Electron {
        /// Kinetic energy in MeV.
        energy_mev: f64,
    },
}

impl RadiationParticle {
    /// Kinetic energy of the particle in MeV.
    pub fn energy_mev(&self) -> f64 {
        match *self {
            RadiationParticle::Proton { energy_mev }
            | RadiationParticle::Alpha { energy_mev }
            | RadiationParticle::Gamma { energy_mev }
            | RadiationParticle::HeavyIon { energy_mev, .. }
            | RadiationParticle::Electron { energy_mev } => energy_mev,
        }
    }

    /// Effective charge number used in Bethe-Bloch stopping.
    pub fn charge_number(&self) -> f64 {
        match *self {
            RadiationParticle::Proton { .. } | RadiationParticle::Electron { .. } => 1.0,
            RadiationParticle::Alpha { .. } => 2.0,
            RadiationParticle::Gamma { .. } => 0.0,
            RadiationParticle::HeavyIon { atomic_number, .. } => f64::from(atomic_number),
        }
    }

    /// Particle rest mass in atomic mass units (u).
    pub fn mass_amu(&self) -> f64 {
        match *self {
            RadiationParticle::Proton { .. } => 1.007_276,
            RadiationParticle::Alpha { .. } => 4.002_602,
            RadiationParticle::Gamma { .. } => 0.0,
            RadiationParticle::HeavyIon { mass_number, .. } => f64::from(mass_number),
            RadiationParticle::Electron { .. } => 5.485_799e-4,
        }
    }

    /// Linear Energy Transfer (LET) estimate in keV/µm for the current
    /// energy, using a simplified Bethe-Bloch formula in water-equivalent
    /// material.
    ///
    /// This is an approximate analytical form suitable for relative
    /// comparisons and first-order energy deposition modeling. For precise
    /// LET values use tabulated SRIM/PSTAR data.
    pub fn estimated_let_kev_per_um(&self) -> f64 {
        let z = self.charge_number();
        if z < 1e-10 {
            // Photons: LET not well-defined; return mass attenuation proxy
            return gamma_let_proxy(self.energy_mev());
        }
        let energy_mev = self.energy_mev();
        let mass_amu = self.mass_amu();
        if mass_amu < 1e-10 || energy_mev < 1e-20 {
            return 0.0;
        }
        bethe_bloch_let(z, mass_amu, energy_mev)
    }

    /// Whether this particle is charged (deposits energy via Coulomb
    /// interactions along a continuous track).
    pub fn is_charged(&self) -> bool {
        !matches!(self, RadiationParticle::Gamma { .. })
    }
}

impl std::fmt::Display for RadiationParticle {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RadiationParticle::Proton { energy_mev } => {
                write!(f, "Proton ({energy_mev:.2} MeV)")
            }
            RadiationParticle::Alpha { energy_mev } => {
                write!(f, "Alpha ({energy_mev:.2} MeV)")
            }
            RadiationParticle::Gamma { energy_mev } => {
                write!(f, "Gamma ({energy_mev:.2} MeV)")
            }
            RadiationParticle::HeavyIon {
                atomic_number,
                mass_number,
                energy_mev,
            } => {
                write!(f, "HeavyIon (Z={atomic_number}, A={mass_number}, {energy_mev:.2} MeV)")
            }
            RadiationParticle::Electron { energy_mev } => {
                write!(f, "Electron ({energy_mev:.2} MeV)")
            }
        }
    }
}

// ───────────────────────────────── track ───────────────────────────────────

/// A single segment of a radiation track.
#[derive(Debug, Clone)]
pub struct TrackSegment {
    /// Start position (Å).
    pub start: Vector3D,
    /// End position (Å).
    pub end: Vector3D,
    /// Energy deposited in this segment (eV).
    pub deposited_energy_ev: f64,
    /// Local LET at the midpoint (keV/µm).
    pub let_kev_per_um: f64,
}

impl TrackSegment {
    /// Length of this segment in Angstroms.
    pub fn length(&self) -> f64 {
        let d = self.end - self.start;
        d.norm()
    }

    /// Midpoint of the segment.
    pub fn midpoint(&self) -> Vector3D {
        0.5 * (self.start + self.end)
    }
}

/// Discretized 3-D radiation track through a simulation volume.
///
/// The track records the path of an ionizing particle and the energy
/// deposited along each segment. This information drives downstream PKA
/// injection and radical generation.
#[derive(Debug, Clone)]
pub struct RadiationTrack {
    /// The incident particle that created this track.
    pub particle: RadiationParticle,
    /// Ordered segments from entry to exit / stopping.
    pub segments: Vec<TrackSegment>,
    /// Total energy deposited in the volume (eV).
    pub total_deposited_ev: f64,
    /// Total path length through the volume (Å).
    pub total_path_length: f64,
}

impl RadiationTrack {
    /// Entry point of the track (first segment start).
    pub fn entry_point(&self) -> Option<Vector3D> {
        self.segments.first().map(|s| s.start)
    }

    /// Exit / stopping point (last segment end).
    pub fn exit_point(&self) -> Option<Vector3D> {
        self.segments.last().map(|s| s.end)
    }

    /// Mean LET along the track (keV/µm).
    pub fn mean_let(&self) -> f64 {
        if self.segments.is_empty() {
            return 0.0;
        }
        let total_let: f64 = self.segments.iter().map(|s| s.let_kev_per_um).sum();
        total_let / self.segments.len() as f64
    }

    /// Iterate over deposition points, yielding (position, energy_eV) pairs
    /// at each segment midpoint.
    pub fn deposition_points(&self) -> Vec<(Vector3D, f64)> {
        self.segments.iter().map(|s| (s.midpoint(), s.deposited_energy_ev)).collect()
    }
}

impl std::fmt::Display for RadiationTrack {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "=== Radiation Track ===")?;
        writeln!(f, "Particle:      {}", self.particle)?;
        writeln!(f, "Segments:      {}", self.segments.len())?;
        writeln!(f, "Path length:   {:.2} Å", self.total_path_length)?;
        writeln!(f, "Deposited:     {:.1} eV", self.total_deposited_ev)?;
        writeln!(f, "Mean LET:      {:.2} keV/µm", self.mean_let())?;
        Ok(())
    }
}

// ───────────────────────────────── generator ──────────────────────────────

/// Builds a [`RadiationTrack`] through a simulation volume.
///
/// Uses Bethe-Bloch stopping power with Gaussian angular straggling to
/// produce a physically motivated (though approximate) track. The generator
/// discretizes the path into segments of configurable length.
///
/// # Example
///
/// ```ignore
/// use gumol_core::Vector3D;
/// use gumol_sim::radiation::track::{RadiationParticle, TrackGenerator};
///
/// let particle = RadiationParticle::Proton { energy_mev: 100.0 };
/// let entry = Vector3D::new(0.0, 15.0, 15.0);
/// let direction = Vector3D::new(1.0, 0.0, 0.0);
///
/// let gen = TrackGenerator::new(30.0); // 30 Å cell length
/// let track = gen.generate(particle, entry, direction);
/// ```
pub struct TrackGenerator {
    /// Length of the cubic simulation volume along each axis (Å).
    cell_length: f64,
    /// Segment step size (Å).  Smaller = more segments = finer resolution.
    step_size: f64,
    /// Mean atomic number of the target material (used in stopping).
    target_z: f64,
    /// Mean atomic mass of the target material (u).
    target_a: f64,
    /// Target density (g/cm³).
    target_density: f64,
    /// Mean excitation energy I of the target (MeV).
    target_mean_excitation_mev: f64,
    /// Radiation length X₀ of the target (g/cm²), used for angular straggling.
    target_radiation_length_g_cm2: f64,
    /// When `true`, apply Landau-style energy-loss variance per segment.
    energy_straggling: bool,
    /// Relative sigma for energy straggling (fraction of mean deposition).
    energy_straggling_sigma: f64,
    /// Seed for deterministic straggling draws (reproducible without an RNG).
    straggling_seed: u64,
    /// Optional mass attenuation coefficient (cm²/g); otherwise a water proxy is used.
    photon_mass_attenuation: Option<f64>,
}

impl TrackGenerator {
    /// Create a generator with defaults for water-equivalent tissue.
    pub fn new(cell_length: f64) -> TrackGenerator {
        assert!(cell_length > 0.0, "Cell length must be positive");
        TrackGenerator {
            cell_length,
            step_size: 1.0,
            // Water molecule: Z = 10, A = 18.015 → Z/A ≈ 0.555
            target_z: 10.0,
            target_a: 18.015,
            target_density: 1.0,                  // g/cm³
            target_mean_excitation_mev: 75.0e-6,  // I(water) = 75 eV
            target_radiation_length_g_cm2: 36.08, // X₀(water)
            energy_straggling: false,
            energy_straggling_sigma: 0.15,
            straggling_seed: 0,
            photon_mass_attenuation: None,
        }
    }

    /// Override the photon mass attenuation coefficient in cm²/g.
    /// Supply a value appropriate for the photon energy and material. The default
    /// is the exploratory water proxy 0.05 / sqrt(E/MeV), not a tabulated model.
    pub fn set_photon_mass_attenuation(&mut self, coefficient: f64) {
        assert!(coefficient.is_finite() && coefficient >= 0.0);
        self.photon_mass_attenuation = Some(coefficient);
    }

    /// Set the segment step size (Å). Default: 1.0 Å.
    pub fn set_step_size(&mut self, step: f64) {
        assert!(step > 0.0, "Step size must be positive");
        self.step_size = step;
    }

    /// Set target material parameters (atomic number, mass, density).
    ///
    /// The mean excitation energy is estimated with Bloch's rule
    /// (I ≈ 10 eV · Z) and the radiation length with the PDG approximate
    /// formula. Use [`TrackGenerator::set_mean_excitation_energy`] and
    /// [`TrackGenerator::set_radiation_length`] to override them with
    /// tabulated values.
    pub fn set_target_material(&mut self, z: f64, a: f64, density_g_per_cm3: f64) {
        assert!(z > 0.0 && a > 0.0 && density_g_per_cm3 > 0.0);
        self.target_z = z;
        self.target_a = a;
        self.target_density = density_g_per_cm3;
        // Bloch's rule: I ≈ 10 eV × Z
        self.target_mean_excitation_mev = 10.0e-6 * z;
        // PDG approximate radiation length for elements (g/cm²)
        self.target_radiation_length_g_cm2 = 716.4 * a / (z * (z + 1.0) * (287.0 / z.sqrt()).ln());
    }

    /// Override the mean excitation energy I of the target (in MeV).
    pub fn set_mean_excitation_energy(&mut self, i_mev: f64) {
        assert!(i_mev > 0.0, "Mean excitation energy must be positive");
        self.target_mean_excitation_mev = i_mev;
    }

    /// Override the radiation length X₀ of the target (in g/cm²).
    pub fn set_radiation_length(&mut self, x0_g_cm2: f64) {
        assert!(x0_g_cm2 > 0.0, "Radiation length must be positive");
        self.target_radiation_length_g_cm2 = x0_g_cm2;
    }

    /// Enable or disable per-segment energy-loss straggling.
    ///
    /// When enabled, deposited energy per step is perturbed by a
    /// deterministic Gaussian draw (σ = `sigma_fraction` × mean deposition).
    /// Use [`TrackGenerator::set_straggling_seed`] for reproducible tracks.
    pub fn set_energy_straggling(&mut self, enabled: bool, sigma_fraction: f64) {
        assert!(sigma_fraction >= 0.0, "Straggling sigma must be non-negative");
        self.energy_straggling = enabled;
        self.energy_straggling_sigma = sigma_fraction;
    }

    /// Set the seed used for deterministic straggling draws.
    pub fn set_straggling_seed(&mut self, seed: u64) {
        self.straggling_seed = seed;
    }

    /// Whether energy straggling is enabled.
    pub fn energy_straggling_enabled(&self) -> bool {
        self.energy_straggling
    }

    /// LET (keV/µm) of a particle with charge `z` and mass `mass_amu` at
    /// `energy_mev`, in the configured target material.
    fn let_in_target(&self, z: f64, mass_amu: f64, energy_mev: f64) -> f64 {
        bethe_bloch_let_in_material(
            z,
            mass_amu,
            energy_mev,
            self.target_z / self.target_a,
            self.target_mean_excitation_mev,
            self.target_density,
        )
    }

    /// Generate a radiation track through the simulation volume.
    ///
    /// The track starts at `entry` and propagates along `direction` until
    /// the particle either exits the cell, runs out of energy, or (for
    /// photons) undergoes a single Compton-like interaction.
    pub fn generate(
        &self,
        particle: RadiationParticle,
        entry: Vector3D,
        direction: Vector3D,
    ) -> RadiationTrack {
        assert!(
            direction.norm2().is_finite() && direction.norm2() > 1e-30,
            "Direction must be non-zero"
        );
        assert!(particle.energy_mev().is_finite(), "particle energy must be finite");
        assert!(self.inside_cell(&entry), "track entry must be inside the cell");
        let dir = direction.normalized();

        if particle.energy_mev() < 0.0 {
            log::warn!(
                "TrackGenerator: negative particle energy ({:.3} MeV) — returning empty track",
                particle.energy_mev()
            );
            return RadiationTrack {
                particle,
                segments: Vec::new(),
                total_deposited_ev: 0.0,
                total_path_length: 0.0,
            };
        }

        if !particle.is_charged() {
            return self.generate_photon_track(particle, entry, dir);
        }

        self.generate_charged_track(particle, entry, dir)
    }

    /// Generate track for a charged particle using Bethe-Bloch stepping.
    fn generate_charged_track(
        &self,
        particle: RadiationParticle,
        entry: Vector3D,
        initial_dir: Vector3D,
    ) -> RadiationTrack {
        let mut segments = Vec::new();
        let mut pos = entry;
        let mut dir = initial_dir;
        let mut energy_mev = particle.energy_mev();
        let z = particle.charge_number();
        let mass_amu = particle.mass_amu();
        let mut total_deposited = 0.0;
        let mut total_path = 0.0;

        let max_segments = (self.cell_length / self.step_size * 3.0) as usize + 100;

        for seg_idx in 0..max_segments {
            if energy_mev < 1e-6 {
                break;
            }

            // LET at current energy, in the configured target material
            let let_kev_um = self.let_in_target(z, mass_amu, energy_mev);
            // Convert keV/µm → eV/Å  (1 µm = 10000 Å, 1 keV = 1000 eV)
            let de_per_angstrom = let_kev_um * 1000.0 / 10000.0; // eV/Å
            let boundary_step = self.step_size * self.clip_fraction(&pos, &dir);
            if boundary_step <= 0.0 {
                break;
            }
            let mean_deposited_ev = de_per_angstrom * boundary_step;
            let proposed = if self.energy_straggling && mean_deposited_ev > 0.0 {
                apply_energy_straggling(
                    mean_deposited_ev,
                    self.energy_straggling_sigma,
                    self.straggling_seed,
                    seg_idx,
                )
            } else {
                mean_deposited_ev
            };
            let remaining_ev = (particle.energy_mev() * 1e6 - total_deposited).max(0.0);
            let deposited_ev = proposed.min(remaining_ev);
            // Stop within the segment when the particle exhausts its energy.
            let step = if proposed > remaining_ev {
                boundary_step * remaining_ev / proposed
            } else {
                boundary_step
            };
            let new_pos = pos + step * dir;
            segments.push(TrackSegment {
                start: pos,
                end: new_pos,
                deposited_energy_ev: deposited_ev,
                let_kev_per_um: let_kev_um,
            });
            total_deposited += deposited_ev;
            total_path += step;
            energy_mev = (particle.energy_mev() * 1e6 - total_deposited).max(0.0) / 1e6;
            if boundary_step < self.step_size || energy_mev <= 0.0 {
                break;
            }

            // Small-angle scattering (Highland formula approximation)
            let x0_cm = self.target_radiation_length_g_cm2 / self.target_density;
            dir = apply_angular_straggling_seeded(
                dir,
                energy_mev,
                z,
                mass_amu,
                step,
                x0_cm,
                self.straggling_seed,
                seg_idx,
            );
            pos = new_pos;
        }

        info!(
            "Generated {} track: {} segments, {:.1} eV deposited over {:.1} Å",
            particle,
            segments.len(),
            total_deposited,
            total_path,
        );

        RadiationTrack {
            particle,
            segments,
            total_deposited_ev: total_deposited,
            total_path_length: total_path,
        }
    }

    /// Sample an exponential free path, allowing transmission without interaction.
    /// Energy transfer on interaction remains an exploratory Compton approximation.
    fn generate_photon_track(
        &self,
        particle: RadiationParticle,
        entry: Vector3D,
        dir: Vector3D,
    ) -> RadiationTrack {
        let mut max_depth = f64::INFINITY;
        for d in 0..3 {
            if dir[d] > 0.0 {
                max_depth = max_depth.min((self.cell_length - entry[d]) / dir[d]);
            } else if dir[d] < 0.0 {
                max_depth = max_depth.min(-entry[d] / dir[d]);
            }
        }
        let energy_mev = particle.energy_mev();
        let mu = self.photon_mass_attenuation.unwrap_or_else(|| {
            if energy_mev > 0.0 {
                0.05 / energy_mev.sqrt()
            } else {
                0.0
            }
        }) * self.target_density
            * 1e-8; // cm⁻¹ -> Å⁻¹
        let u = straggling_hash(
            self.straggling_seed ^ 0xA076_1D64_78BD_642F,
            (entry[0].to_bits() ^ entry[1].to_bits() ^ entry[2].to_bits()) as usize,
        )
        .clamp(f64::EPSILON, 1.0 - f64::EPSILON);
        let depth = if mu > 0.0 {
            -(-u).ln_1p() / mu
        } else {
            f64::INFINITY
        };
        if depth >= max_depth || energy_mev <= 0.0 {
            return RadiationTrack {
                particle,
                segments: Vec::new(),
                total_deposited_ev: 0.0,
                total_path_length: max_depth.max(0.0),
            };
        }
        let deposited_ev = energy_mev * (energy_mev / (energy_mev + 0.511)) * 1e6;
        RadiationTrack {
            particle,
            segments: vec![TrackSegment {
                start: entry,
                end: entry + depth * dir,
                deposited_energy_ev: deposited_ev,
                let_kev_per_um: gamma_let_proxy(energy_mev),
            }],
            total_deposited_ev: deposited_ev,
            total_path_length: depth,
        }
    }

    /// Whether a position is inside the simulation cell [0, cell_length]³.
    fn inside_cell(&self, pos: &Vector3D) -> bool {
        pos[0] >= 0.0
            && pos[0] <= self.cell_length
            && pos[1] >= 0.0
            && pos[1] <= self.cell_length
            && pos[2] >= 0.0
            && pos[2] <= self.cell_length
    }

    /// Fraction of `step_size` that stays inside the cell along `dir`.
    #[expect(
        clippy::manual_clamp,
        reason = "preserve f64 min/max NaN and signed-zero semantics"
    )]
    fn clip_fraction(&self, pos: &Vector3D, dir: &Vector3D) -> f64 {
        let mut t_min = f64::MAX;
        for axis in 0..3 {
            if dir[axis].abs() < 1e-30 {
                continue;
            }
            let t_low = -pos[axis] / dir[axis];
            let t_high = (self.cell_length - pos[axis]) / dir[axis];
            let t_exit = t_low.max(t_high);
            if t_exit >= 0.0 {
                t_min = t_min.min(t_exit);
            }
        }
        (t_min / self.step_size).min(1.0).max(0.0)
    }
}

// ───────────────────────────────── physics helpers ─────────────────────────

/// Apply deterministic Gaussian energy straggling to a mean deposition.
///
/// Uses a hash-based Box-Muller normal draw so tracks are reproducible without
/// an external RNG while preserving true Gaussian variance and tails.
fn apply_energy_straggling(mean_ev: f64, sigma_fraction: f64, seed: u64, segment: usize) -> f64 {
    let z = straggling_gaussian(seed, segment, 0xA5A5_5A5A_1234_5678);
    let perturbed = mean_ev * (1.0 + sigma_fraction * z);
    perturbed.max(0.0)
}

/// Deterministic Box-Muller standard normal draw N(0, 1) clamped to [-4, 4].
fn straggling_gaussian(seed: u64, segment: usize, stream_tag: u64) -> f64 {
    let u1 = straggling_hash(seed ^ stream_tag, segment.wrapping_mul(2)).clamp(1e-12, 1.0 - 1e-12);
    let u2 = straggling_hash(seed ^ stream_tag, segment.wrapping_mul(2).wrapping_add(1));
    let r = (-2.0 * u1.ln()).sqrt();
    let theta = 2.0 * std::f64::consts::PI * u2;
    (r * theta.cos()).clamp(-4.0, 4.0)
}

/// Deterministic hash → uniform [0, 1) for straggling draws.
fn straggling_hash(seed: u64, segment: usize) -> f64 {
    let mut x = seed.wrapping_add(segment as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    (x as f64) / (u64::MAX as f64)
}

/// Simplified Bethe-Bloch electronic stopping power for charged particles
/// in water-equivalent material.
///
/// Returns LET in keV/µm.
///
/// Uses the non-relativistic form:
///
/// $$  -\frac{dE}{dx} \propto \frac{z^2}{\beta^2}
///     \left[\ln\frac{2 m_e c^2 \beta^2}{I(1-\beta^2)} - \beta^2\right] $$
///
/// where $\beta = v/c$, $I$ is the mean excitation energy of the target.
///
/// This is the water-equivalent version; see
/// [`bethe_bloch_let_in_material`] for arbitrary targets.
fn bethe_bloch_let(z: f64, mass_amu: f64, energy_mev: f64) -> f64 {
    // Water: Z/A ≈ 10/18 = 0.555, I = 75 eV, ρ = 1 g/cm³
    bethe_bloch_let_in_material(z, mass_amu, energy_mev, 0.555, 75.0e-6, 1.0)
}

/// Simplified Bethe-Bloch electronic stopping power for charged particles
/// in an arbitrary target material.
///
/// # Arguments
/// * `z`, `mass_amu`, `energy_mev` - charge, mass (u) and kinetic energy of
///   the projectile
/// * `target_z_over_a` - mean Z/A ratio of the target
/// * `mean_excitation_mev` - mean excitation energy I of the target (MeV)
/// * `density` - target density (g/cm³)
///
/// Returns LET in keV/µm.
fn bethe_bloch_let_in_material(
    z: f64,
    mass_amu: f64,
    energy_mev: f64,
    target_z_over_a: f64,
    mean_excitation_mev: f64,
    density: f64,
) -> f64 {
    // Physical constants
    const ME_MEV: f64 = 0.511; // electron rest mass (MeV/c²)
    const K: f64 = 0.307_075; // 4π Nₐ rₑ² mₑ c² (MeV cm²/mol)

    if energy_mev < 0.0 {
        return 0.0;
    }
    if energy_mev < 1e-12 || mass_amu < 1e-12 {
        return 0.0;
    }

    // β² = 1 - 1/(1 + T/(Mc²))²   where T = kinetic energy
    let mass_mev = mass_amu * 931.494;
    let gamma = 1.0 + energy_mev / mass_mev;
    let beta2 = 1.0 - 1.0 / (gamma * gamma);
    if beta2 < 1e-20 {
        return 0.0;
    }

    // Tmax (max energy transfer to free electron)
    let tmax = 2.0 * ME_MEV * beta2 * gamma * gamma
        / (1.0 + 2.0 * gamma * ME_MEV / mass_mev + (ME_MEV / mass_mev).powi(2));

    let arg =
        2.0 * ME_MEV * beta2 * gamma * gamma * tmax / (mean_excitation_mev * mean_excitation_mev);
    if arg <= 0.0 {
        return 0.0;
    }

    // dE/dx in MeV·cm²/g
    let dedx = K * z * z * target_z_over_a / beta2 * (0.5 * arg.ln() - beta2);
    if dedx <= 0.0 {
        return 0.0;
    }

    // Convert MeV·cm²/g → keV/µm  (for density ρ g/cm³, 1 cm = 1e4 µm)
    dedx * density * 1000.0 / 1.0e4 // keV/µm
}

/// Proxy "LET" for photons based on mass attenuation in water.
/// Returns an effective keV/µm for relative comparisons only.
fn gamma_let_proxy(energy_mev: f64) -> f64 {
    if energy_mev < 1e-12 {
        return 0.0;
    }
    // Very rough: µ/ρ ~ 0.05 cm²/g for 1 MeV photons in water
    // Effective: dE/dx ~ E * µ/ρ * ρ, expressed in keV/µm
    let mu_rho = 0.05 / energy_mev.sqrt(); // crude energy dependence
    energy_mev * 1000.0 * mu_rho * 1.0 / 1.0e4
}

/// Apply small-angle scattering (angular straggling) to the direction.
///
/// Uses a Highland-like RMS scattering angle:
///
/// $$ \theta_0 = \frac{13.6 \text{ MeV}}{p\beta c}\, z \sqrt{x/X_0} $$
///
/// For simplicity we perturb the direction by a deterministic angle
/// proportional to θ₀ (stochastic sampling requires an RNG which we
/// avoid here for reproducibility; users can seed via `rand` externally).
/// The radiation length `x0_cm` (in cm) of the target material controls the
/// scattering strength (X₀ for water ≈ 36.08 g/cm² → 36.08 cm at ρ=1).
#[cfg(test)]
fn apply_angular_straggling_with_x0(
    dir: Vector3D,
    energy_mev: f64,
    z: f64,
    mass_amu: f64,
    step_angstrom: f64,
    x0_cm: f64,
) -> Vector3D {
    apply_angular_straggling_seeded(dir, energy_mev, z, mass_amu, step_angstrom, x0_cm, 0, 0)
}

/// Apply 3-D small-angle multiple Coulomb scattering (Highland formula) using
/// two independent Gaussian transverse deflections along an orthonormal basis
/// perpendicular to `dir`. This prevents coherent single-plane curling while
/// remaining 100% deterministic for a given `(seed, segment)`.
#[allow(clippy::too_many_arguments)]
fn apply_angular_straggling_seeded(
    dir: Vector3D,
    energy_mev: f64,
    z: f64,
    mass_amu: f64,
    step_angstrom: f64,
    x0_cm: f64,
    seed: u64,
    segment: usize,
) -> Vector3D {
    if energy_mev < 1e-6 || mass_amu < 1e-12 {
        return dir;
    }

    let mass_mev = mass_amu * 931.494;
    let total_e = energy_mev + mass_mev;
    let p = (total_e * total_e - mass_mev * mass_mev).sqrt(); // MeV/c
    let beta = p / total_e;

    if p * beta < 1e-12 {
        return dir;
    }

    let step_cm = step_angstrom * 1e-8;
    let x_over_x0 = step_cm / x0_cm;
    if x_over_x0 < 1e-30 {
        return dir;
    }

    let log_term = (1.0 + 0.038 * x_over_x0.ln()).max(0.1);
    let theta_rms = 13.6 / (p * beta) * z.abs() * x_over_x0.sqrt() * log_term;

    if theta_rms.abs() < 1e-15 {
        return dir;
    }

    let perp1 = perpendicular_vector(dir);
    let perp2 = (dir ^ perp1).normalized();

    // Sample two independent plane-projected Gaussian angles (theta_x, theta_y)
    let gx = straggling_gaussian(seed, segment, 0x3C6E_F372_FE94_F82A);
    let gy = straggling_gaussian(seed, segment, 0xBB67_AE85_84CA_A73B);
    let theta_x = theta_rms * gx;
    let theta_y = theta_rms * gy;
    let theta = (theta_x * theta_x + theta_y * theta_y).sqrt();
    if theta < 1e-15 {
        return dir;
    }

    let transverse_dir = (perp1 * (theta_x / theta) + perp2 * (theta_y / theta)).normalized();
    let rotated = dir * theta.cos() + transverse_dir * theta.sin();
    rotated.normalized()
}

/// Find an arbitrary unit vector perpendicular to `v`.
fn perpendicular_vector(v: Vector3D) -> Vector3D {
    let candidate = if v[0].abs() < 0.9 {
        Vector3D::new(1.0, 0.0, 0.0)
    } else {
        Vector3D::new(0.0, 1.0, 0.0)
    };
    // Gram-Schmidt
    let dot = v[0] * candidate[0] + v[1] * candidate[1] + v[2] * candidate[2];
    let perp = candidate - dot * v;
    let n = perp.norm();
    if n < 1e-15 {
        return Vector3D::new(0.0, 0.0, 1.0);
    }
    perp / n
}

// ────────────────────────────────── helpers for integration ────────────────

/// Find the atom in `system` nearest to `position` (minimum-image).
pub fn nearest_atom(system: &System, position: &Vector3D) -> usize {
    let mut best = 0;
    let mut best_d2 = f64::MAX;
    for i in 0..system.size() {
        let mut d = system.particles().position[i] - *position;
        system.cell.vector_image(&mut d);
        let d2 = d.norm2();
        if d2 < best_d2 {
            best_d2 = d2;
            best = i;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn proton_properties() {
        let p = RadiationParticle::Proton { energy_mev: 100.0 };
        assert_relative_eq!(p.energy_mev(), 100.0);
        assert_relative_eq!(p.charge_number(), 1.0);
        assert!(p.mass_amu() > 1.0 && p.mass_amu() < 1.01);
        assert!(p.is_charged());
    }

    #[test]
    fn alpha_properties() {
        let a = RadiationParticle::Alpha { energy_mev: 5.0 };
        assert_relative_eq!(a.charge_number(), 2.0);
        assert!(a.mass_amu() > 4.0 && a.mass_amu() < 4.01);
    }

    #[test]
    fn gamma_not_charged() {
        let g = RadiationParticle::Gamma { energy_mev: 1.0 };
        assert!(!g.is_charged());
        assert_relative_eq!(g.charge_number(), 0.0);
        assert_relative_eq!(g.mass_amu(), 0.0);
    }

    #[test]
    fn heavy_ion_properties() {
        let fe = RadiationParticle::HeavyIon {
            atomic_number: 26,
            mass_number: 56,
            energy_mev: 500.0,
        };
        assert_relative_eq!(fe.charge_number(), 26.0);
        assert_relative_eq!(fe.mass_amu(), 56.0);
    }

    #[test]
    fn display_formatting() {
        let p = RadiationParticle::Proton { energy_mev: 150.0 };
        let s = format!("{p}");
        assert!(s.contains("Proton"));
        assert!(s.contains("150.00"));
    }

    #[test]
    fn bethe_bloch_positive_for_proton() {
        let let_val = bethe_bloch_let(1.0, 1.007, 100.0);
        assert!(let_val > 0.0, "LET should be positive, got {let_val}");
    }

    #[test]
    fn bethe_bloch_higher_for_alpha() {
        let let_proton = bethe_bloch_let(1.0, 1.007, 100.0);
        // Alpha at same velocity → 4× the LET (z²)
        let let_alpha = bethe_bloch_let(2.0, 4.003, 400.0);
        assert!(let_alpha > let_proton);
    }

    #[test]
    fn bethe_bloch_zero_for_zero_energy() {
        assert_relative_eq!(bethe_bloch_let(1.0, 1.0, 0.0), 0.0);
    }

    #[test]
    fn track_generator_creates_segments() {
        let gen = TrackGenerator::new(50.0);
        let particle = RadiationParticle::Proton { energy_mev: 10.0 };
        let entry = Vector3D::new(0.0, 25.0, 25.0);
        let dir = Vector3D::new(1.0, 0.0, 0.0);

        let track = gen.generate(particle, entry, dir);
        assert!(!track.segments.is_empty());
        assert!(track.total_deposited_ev > 0.0);
        assert!(track.total_path_length > 0.0);
    }

    #[test]
    fn track_generator_photon() {
        let gen = TrackGenerator::new(30.0);
        let gamma = RadiationParticle::Gamma { energy_mev: 1.0 };
        let entry = Vector3D::new(0.0, 15.0, 15.0);
        let dir = Vector3D::new(1.0, 0.0, 0.0);

        let track = gen.generate(gamma, entry, dir);
        // A nanometre-scale water box should usually transmit a MeV photon.
        assert!(track.segments.is_empty());
        assert_eq!(track.total_deposited_ev, 0.0);
    }

    #[test]
    fn charged_track_cannot_deposit_more_than_incident_energy() {
        let mut gen = TrackGenerator::new(1e8);
        gen.set_step_size(1e7);
        let energy_mev = 0.1;
        let track = gen.generate(
            RadiationParticle::Proton { energy_mev },
            Vector3D::new(0.0, 5e7, 5e7),
            Vector3D::new(1.0, 0.0, 0.0),
        );
        assert!(track.total_deposited_ev <= energy_mev * 1e6);
    }

    #[test]
    fn photon_transmission_matches_exponential_attenuation() {
        let mut gen = TrackGenerator::new(1e8); // 1 cm
        gen.set_photon_mass_attenuation(1.0); // at default density: mu = 1 / cm
        let mut transmitted = 0;
        let n = 10000;
        for seed in 0..n {
            gen.set_straggling_seed(seed);
            let track = gen.generate(
                RadiationParticle::Gamma { energy_mev: 1.0 },
                Vector3D::new(0.0, 5e7, 5e7),
                Vector3D::new(1.0, 0.0, 0.0),
            );
            transmitted += usize::from(track.segments.is_empty());
            assert!(track.total_path_length <= 1e8);
            assert!(track.total_deposited_ev <= 1e6);
        }
        // About 4 binomial standard deviations; fixed seeds make this reproducible.
        assert!((transmitted as f64 / n as f64 - (-1.0_f64).exp()).abs() < 0.02);
    }

    #[test]
    fn track_display() {
        let gen = TrackGenerator::new(30.0);
        let p = RadiationParticle::Proton { energy_mev: 5.0 };
        let track = gen.generate(p, Vector3D::new(0.0, 15.0, 15.0), Vector3D::new(1.0, 0.0, 0.0));
        let s = format!("{track}");
        assert!(s.contains("Radiation Track"));
        assert!(s.contains("Proton"));
    }

    #[test]
    fn deposition_points() {
        let gen = TrackGenerator::new(20.0);
        let p = RadiationParticle::Alpha { energy_mev: 2.0 };
        let track = gen.generate(p, Vector3D::new(0.0, 10.0, 10.0), Vector3D::new(1.0, 0.0, 0.0));
        let points = track.deposition_points();
        assert_eq!(points.len(), track.segments.len());
        for (pos, e) in &points {
            assert!(e > &0.0);
            assert!(pos[0] >= 0.0);
        }
    }

    #[test]
    fn perpendicular_is_orthogonal() {
        let v = Vector3D::new(1.0, 0.0, 0.0);
        let p = perpendicular_vector(v);
        let dot = v[0] * p[0] + v[1] * p[1] + v[2] * p[2];
        assert!(dot.abs() < 1e-10);
    }

    #[test]
    fn angular_straggling_preserves_unit() {
        let dir = Vector3D::new(1.0, 0.0, 0.0);
        let new_dir = apply_angular_straggling_with_x0(dir, 100.0, 1.0, 1.007, 1.0, 36.08);
        assert_relative_eq!(new_dir.norm(), 1.0, epsilon = 1e-10);
    }

    #[test]
    fn angular_straggling_is_3d_isotropic_not_coplanar() {
        let dir = Vector3D::new(1.0, 0.0, 0.0);
        let mut sum = [0.0, 0.0];
        let mut sum_squared = [0.0, 0.0];
        let n = 200;
        for seg in 0..n {
            let deflected =
                apply_angular_straggling_seeded(dir, 10.0, 1.0, 1.007, 1.0, 36.08, 42, seg);
            sum[0] += deflected[1];
            sum[1] += deflected[2];
            sum_squared[0] += deflected[1] * deflected[1];
            sum_squared[1] += deflected[2] * deflected[2];
        }
        // Both transverse axes (y and z) must be excited (not confined to a single plane)
        assert!(sum_squared[0] > 0.0 && sum_squared[1] > 0.0);
        let ratio = sum_squared[0] / sum_squared[1];
        assert!(
            ratio > 0.5 && ratio < 2.0,
            "Transverse variance ratio y^2/z^2 should be ~1, got {ratio}"
        );
        // Mean transverse deflection should be much smaller than RMS deflection
        let rms = ((sum_squared[0] + sum_squared[1]) / n as f64).sqrt();
        assert!((sum[0] / n as f64).abs() < 0.25 * rms);
        assert!((sum[1] / n as f64).abs() < 0.25 * rms);
    }

    #[test]
    fn target_material_changes_let() {
        let gen_water = TrackGenerator::new(50.0);
        let mut gen_si = TrackGenerator::new(50.0);
        gen_si.set_target_material(14.0, 28.086, 2.33);

        let z = 1.0;
        let mass = 1.007;
        let energy = 100.0;
        let let_water = gen_water.let_in_target(z, mass, energy);
        let let_si = gen_si.let_in_target(z, mass, energy);

        assert!(let_water > 0.0 && let_si > 0.0);
        assert!(
            (let_si - let_water).abs() > 1e-6,
            "Si and water should differ: water={let_water}, si={let_si}"
        );
    }

    #[test]
    fn energy_straggling_changes_deposition() {
        let mut gen = TrackGenerator::new(30.0);
        gen.set_energy_straggling(true, 0.25);
        gen.set_straggling_seed(42);

        let particle = RadiationParticle::Proton { energy_mev: 50.0 };
        let entry = Vector3D::new(0.0, 15.0, 15.0);
        let dir = Vector3D::new(1.0, 0.0, 0.0);

        let track_straggle = gen.generate(particle, entry, dir);

        let gen_det = TrackGenerator::new(30.0);
        let track_det = gen_det.generate(particle, entry, dir);

        assert!(track_straggle.total_deposited_ev > 0.0);
        // Straggling should produce segment-to-segment variation
        let deps: Vec<f64> =
            track_straggle.segments.iter().map(|s| s.deposited_energy_ev).collect();
        let unique: std::collections::HashSet<u64> =
            deps.iter().map(|d| (d * 1e6) as u64).collect();
        assert!(
            unique.len() > 1 || track_straggle.total_deposited_ev != track_det.total_deposited_ev,
            "Straggling should vary per-segment deposition"
        );
    }

    #[test]
    fn negative_energy_returns_empty_track() {
        let gen = TrackGenerator::new(30.0);
        let particle = RadiationParticle::Proton { energy_mev: -1.0 };
        let track =
            gen.generate(particle, Vector3D::new(0.0, 15.0, 15.0), Vector3D::new(1.0, 0.0, 0.0));
        assert!(track.segments.is_empty());
        assert_relative_eq!(track.total_deposited_ev, 0.0);
    }

    #[test]
    fn bethe_bloch_rejects_negative_energy() {
        assert_relative_eq!(bethe_bloch_let(1.0, 1.0, -5.0), 0.0);
    }
}
