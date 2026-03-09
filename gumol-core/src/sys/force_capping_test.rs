// Unit tests for force capping functionality

use gumol_core::*;
use crate::sys::compute::Forces;
use crate::compute::Compute;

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
fn test_force_capping_config() {
    // Test the internal force_capping_config method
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
fn test_force_capping_config() {
    // Test the internal force_capping_config method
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
    system.cell = UnitCell::cubic(10.0);

    // Add two particles very close together to generate large force
    let mut p1 = Particle::new("Ar");
    p1.position = Vector3D::new(5.0, 5.0, 5.0);
    p1.mass = 39.948;
    p1.charge = 0.0;

    let mut p2 = Particle::new("Ar");
    p2.position = Vector3D::new(5.1, 5.0, 5.0);  // Very close!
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

    // With capping, the max force should be <= the cap
    assert!(max_capped <= 100.0 + 1e-10);  // Add small tolerance

    // Without capping, the force should be much larger (due to very close particles)
    assert!(max_uncapped > 100.0);
}

#[test]
fn test_force_capping_preserves_direction() {
    // Test that force capping preserves direction
    let mut system = System::new();
    system.cell = UnitCell::cubic(10.0);

    let mut p1 = Particle::new("Ar");
    p1.position = Vector3D::new(5.0, 5.0, 5.0);
    p1.mass = 39.948;

    let mut p2 = Particle::new("Ar");
    p2.position = Vector3D::new(5.1, 5.0, 5.0);
    p2.mass = 39.948;

    system.add_molecule(Molecule::new(p1));
    system.add_molecule(Molecule::new(p2));

    let lj = LennardJones {
        epsilon: 1.0,
        sigma: 3.4,
    };
    system.set_pair_potential(("Ar", "Ar"), PairInteraction::new(Box::new(lj), 10.0));

    // Compute forces without capping
    system.disable_force_capping();
    let forces_uncapped = Forces.compute(&system);

    // Compute forces with capping
    system.set_force_capping(Some(100.0));
    let forces_capped = Forces.compute(&system);

    // Check that directions are preserved (forces are scaled)
    for (f_uncapped, f_capped) in forces_uncapped.iter().zip(forces_capped.iter()) {
        if f_uncapped.norm() > 1e-10 {
            let normalized_uncapped = f_uncapped.normalized();
            let normalized_capped = f_capped.normalized();

            // Directions should be the same (within tolerance)
            assert!(
                (normalized_uncapped - normalized_capped).norm() < 1e-10,
                "Force direction not preserved"
            );
        }
    }
}

#[test]
fn test_force_capping_no_effect_on_normal_forces() {
    // Test that force capping doesn't affect normal (small) forces
    let mut system = System::new();
    system.cell = UnitCell::cubic(20.0);

    // Add particles at normal distances
    let mut p1 = Particle::new("Ar");
    p1.position = Vector3D::new(5.0, 5.0, 5.0);
    p1.mass = 39.948;

    let mut p2 = Particle::new("Ar");
    p2.position = Vector3D::new(7.0, 5.0, 5.0);  // Normal distance
    p2.mass = 39.948;

    system.add_molecule(Molecule::new(p1));
    system.add_molecule(Molecule::new(p2));

    let lj = LennardJones {
        epsilon: 1.0,
        sigma: 3.4,
    };
    system.set_pair_potential(("Ar", "Ar"), PairInteraction::new(Box::new(lj), 10.0));

    // Compute forces without capping
    let forces_uncapped = Forces.compute(&system);

    // Compute forces with a very high cap (should have no effect)
    system.set_force_capping(Some(1_000_000.0));
    let forces_capped = Forces.compute(&system);

    // Forces should be nearly identical
    for (f_uncapped, f_capped) in forces_uncapped.iter().zip(forces_capped.iter()) {
        assert!(
            (f_uncapped - f_capped).norm() < 1e-10,
            "Force capping affected normal forces"
        );
    }
}
