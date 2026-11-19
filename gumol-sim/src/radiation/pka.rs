// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! Primary Knock-on Atom (PKA) injection for radiation cascades.
//!
//! Every radiation cascade starts with a PKA: an atom that receives kinetic
//! energy from an incoming particle (neutron, ion, electron). This module
//! converts a specified energy and direction into the correct velocity vector
//! and applies it to a chosen atom in the system.

use gumol_core::{System, Vector3D};

/// PKA injection configuration and executor.
///
/// Converts a kinetic energy (in eV) and direction into a velocity vector
/// using the relativistic-free relation:
///
/// $$ v = \sqrt{2 E_k / m} $$
///
/// where $E_k$ is the kinetic energy in internal units and $m$ is the
/// atomic mass.
///
/// # Example
///
/// ```ignore
/// use gumol_sim::radiation::PKAInjection;
/// use gumol_core::Vector3D;
///
/// // 5 keV PKA along the [1,1,0] direction on atom 0
/// let pka = PKAInjection::new(0, 5000.0, Vector3D::new(1.0, 1.0, 0.0));
/// pka.apply(&mut system);
/// ```
pub struct PKAInjection {
    /// Index of the atom to receive the PKA energy
    atom_index: usize,
    /// Kinetic energy in eV
    energy_ev: f64,
    /// Direction vector (will be normalized internally)
    direction: Vector3D,
}

impl PKAInjection {
    /// Create a new PKA injection.
    ///
    /// # Arguments
    /// * `atom_index` - Index of the atom in the system to knock
    /// * `energy_ev` - Kinetic energy in electronvolts
    /// * `direction` - Direction of the PKA velocity (automatically normalized)
    pub fn new(atom_index: usize, energy_ev: f64, direction: Vector3D) -> PKAInjection {
        assert!(energy_ev > 0.0, "PKA energy must be positive");
        assert!(direction.norm2() > 1e-30, "PKA direction must be non-zero");
        PKAInjection {
            atom_index,
            energy_ev,
            direction,
        }
    }

    /// Create a PKA along a specific crystallographic direction.
    ///
    /// Common directions: [1,0,0], [1,1,0], [1,1,1]
    pub fn along_direction(
        atom_index: usize,
        energy_ev: f64,
        h: f64,
        k: f64,
        l: f64,
    ) -> PKAInjection {
        PKAInjection::new(atom_index, energy_ev, Vector3D::new(h, k, l))
    }

    /// Get the PKA energy in eV.
    pub fn energy_ev(&self) -> f64 {
        self.energy_ev
    }

    /// Get the atom index.
    pub fn atom_index(&self) -> usize {
        self.atom_index
    }

    /// Compute the PKA velocity magnitude in internal units (Å/fs).
    ///
    /// Uses E_k = 0.5 * m * v², so v = sqrt(2 * E_k / m).
    /// Energy is converted from eV to internal units (amu·Å²/fs²).
    fn compute_speed(&self, mass: f64) -> f64 {
        let energy_internal = self.energy_ev * ev_to_internal();
        (2.0 * energy_internal / mass).sqrt()
    }

    /// Apply the PKA to the system, setting the velocity of the target atom.
    ///
    /// The atom's existing velocity is replaced (not added to) with the
    /// PKA velocity, since at keV energies the thermal velocity is negligible.
    ///
    /// # Panics
    /// Panics if `atom_index` is out of range or the atom has zero mass.
    pub fn apply(&self, system: &mut System) {
        assert!(
            self.atom_index < system.size(),
            "PKA atom index {} out of range (system has {} atoms)",
            self.atom_index,
            system.size()
        );

        let mass = system.particles().mass[self.atom_index];
        assert!(mass > 0.0, "PKA target atom has zero mass");

        let speed = self.compute_speed(mass);
        let direction = self.direction.normalized();
        let velocity = speed * direction;

        system.particles_mut().velocity[self.atom_index] = velocity;

        log::info!(
            "PKA injected: atom {} (mass={:.2} u), E={:.1} eV, v={:.4} Å/fs, dir=[{:.3},{:.3},{:.3}]",
            self.atom_index,
            mass,
            self.energy_ev,
            speed,
            direction[0],
            direction[1],
            direction[2],
        );
    }

    /// Compute the PKA velocity vector without applying it (for inspection).
    pub fn velocity(&self, system: &System) -> Vector3D {
        let mass = system.particles().mass[self.atom_index];
        let speed = self.compute_speed(mass);
        speed * self.direction.normalized()
    }
}

/// eV to internal energy units (amu·Å²/fs²) conversion factor.
///
/// 1 eV = 1.60217653e-19 J
/// 1 amu = 1.660538782e-27 kg
/// Internal energy = amu·Å²/fs² = 1.660538782e-27 * 1e-20 / 1e-30 = 1.660538782e-17 J
/// So 1 eV = 1.60217653e-19 / 1.660538782e-17 = 0.009648534 internal units
#[inline]
fn ev_to_internal() -> f64 {
    gumol_core::units::from(1.0, "eV").expect("eV unit conversion failed")
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use gumol_core::{Molecule, Particle, System, UnitCell, Vector3D};

    fn silicon_system() -> System {
        let mut system = System::with_cell(UnitCell::cubic(50.0));
        for i in 0..8 {
            let x = f64::from(i % 2) * 2.715;
            let y = f64::from((i / 2) % 2) * 2.715;
            let z = f64::from(i / 4) * 2.715;
            let p = Particle::with_position("Si", Vector3D::new(x, y, z));
            system.add_molecule(Molecule::new(p));
        }
        system
    }

    #[test]
    fn pka_energy_conservation() {
        let mut system = silicon_system();
        let mass_si = system.particles().mass[0]; // 28.085 u

        let energy_ev = 1000.0;
        let pka = PKAInjection::new(0, energy_ev, Vector3D::new(1.0, 0.0, 0.0));
        pka.apply(&mut system);

        let v = system.particles().velocity[0];
        let ke_internal = 0.5 * mass_si * v.norm2();
        let ke_ev = ke_internal / ev_to_internal();

        assert_relative_eq!(ke_ev, energy_ev, epsilon = 1e-6);
    }

    #[test]
    fn pka_direction() {
        let mut system = silicon_system();

        let dir = Vector3D::new(1.0, 1.0, 0.0);
        let pka = PKAInjection::new(0, 500.0, dir);
        pka.apply(&mut system);

        let v = system.particles().velocity[0];
        let v_norm = v.normalized();
        let d_norm = dir.normalized();

        assert_relative_eq!(v_norm[0], d_norm[0], epsilon = 1e-10);
        assert_relative_eq!(v_norm[1], d_norm[1], epsilon = 1e-10);
        assert_relative_eq!(v_norm[2], d_norm[2], epsilon = 1e-10);
    }

    #[test]
    fn pka_replaces_existing_velocity() {
        let mut system = silicon_system();
        system.particles_mut().velocity[0] = Vector3D::new(1.0, 2.0, 3.0);

        let pka = PKAInjection::new(0, 500.0, Vector3D::new(0.0, 0.0, 1.0));
        pka.apply(&mut system);

        let v = system.particles().velocity[0];
        assert_relative_eq!(v[0], 0.0, epsilon = 1e-10);
        assert_relative_eq!(v[1], 0.0, epsilon = 1e-10);
        assert!(v[2] > 0.0);
    }

    #[test]
    fn pka_crystallographic_direction() {
        let mut system = silicon_system();
        let pka = PKAInjection::along_direction(3, 2000.0, 1.0, 1.0, 1.0);
        pka.apply(&mut system);

        let v = system.particles().velocity[3];
        let expected_dir = Vector3D::new(1.0, 1.0, 1.0).normalized();
        let v_dir = v.normalized();

        assert_relative_eq!(v_dir[0], expected_dir[0], epsilon = 1e-10);
        assert_relative_eq!(v_dir[1], expected_dir[1], epsilon = 1e-10);
        assert_relative_eq!(v_dir[2], expected_dir[2], epsilon = 1e-10);
    }

    #[test]
    #[should_panic(expected = "PKA energy must be positive")]
    fn pka_zero_energy() {
        let _ = PKAInjection::new(0, 0.0, Vector3D::new(1.0, 0.0, 0.0));
    }

    #[test]
    #[should_panic(expected = "PKA atom index 100 out of range")]
    fn pka_out_of_range() {
        let mut system = silicon_system();
        let pka = PKAInjection::new(100, 500.0, Vector3D::new(1.0, 0.0, 0.0));
        pka.apply(&mut system);
    }
}
