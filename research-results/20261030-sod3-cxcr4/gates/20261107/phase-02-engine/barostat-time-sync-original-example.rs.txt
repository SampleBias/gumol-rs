// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Synthetic constrained barostat snapshots and explicitly timed diagnostics.

use std::env;

use gumol_core::units;
use gumol_core::{
    DegreesOfFreedom, Harmonic, Matrix3, Molecule, Particle, System, UnitCell, Vector3D,
};
use gumol_sim::md::{
    AnisoBerendsenBarostat, BarostatStepDiagnostic, BerendsenBarostat, ConstraintPolicy, Integrator,
};
use serde_json::{json, Value};

trait Traced: Integrator {
    fn trace(&self) -> Result<Option<BarostatStepDiagnostic>, String>;
}
impl Traced for BerendsenBarostat {
    fn trace(&self) -> Result<Option<BarostatStepDiagnostic>, String> {
        self.step_diagnostic()
    }
}
impl Traced for AnisoBerendsenBarostat {
    fn trace(&self) -> Result<Option<BarostatStepDiagnostic>, String> {
        self.step_diagnostic()
    }
}

fn matrix(value: Matrix3, unit: Option<&str>) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| unit.map_or(value[i][j], |u| units::to(value[i][j], u).unwrap()))
    })
}

fn vecs(values: &[Vector3D]) -> Vec<[f64; 3]> {
    values.iter().map(|v| [v[0], v[1], v[2]]).collect()
}

fn trace(value: BarostatStepDiagnostic) -> Value {
    let old = value.previous_cell.lengths();
    let current = value.current_cell.lengths();
    let impulse = value.constraint_impulse.map(|v| json!({"position_virial_kj_mol": matrix(v.position_virial, Some("kJ/mol")), "velocity_virial_kj_mol": matrix(v.velocity_virial, Some("kJ/mol")), "sum_virial_kj_mol": matrix(v.step_average_virial, Some("kJ/mol"))}));
    json!({"timestep_fs": value.timestep_fs, "previous_cell_a": [old[0], old[1], old[2]], "current_cell_a": [current[0], current[1], current[2]], "applied_scale": matrix(value.applied_scale, None), "next_scale": matrix(value.next_scale, None), "feedback_tensor_bar": matrix(value.feedback_tensor, Some("bar")), "feedback_positions_a": vecs(&value.feedback_positions), "feedback_velocities_a_fs": vecs(&value.feedback_velocities), "constraint_impulse": impulse})
}

fn snapshot(
    system: &System,
    step: u32,
    dt: f64,
    diagnostic: Option<BarostatStepDiagnostic>,
) -> Value {
    let cell = system.cell.lengths();
    json!({"step": step, "time_ps": f64::from(step) * dt / 1000.0, "cell_a": [cell[0], cell[1], cell[2]], "positions_a": vecs(system.particles().position), "velocities_a_fs": vecs(system.particles().velocity), "pressure_bar": units::to(system.pressure(), "bar").unwrap(), "trace": diagnostic.map(trace)})
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3, "expected timestep in fs and isotropic or semi_isotropic");
    let dt: f64 = args[1].parse().expect("invalid timestep");
    assert!(dt == 1.0 || dt == 2.0);
    let pressure = units::from(100.0, "bar").unwrap();
    let compressibility = units::from(0.01, "bar^-1").unwrap();
    let tau = 1000.0 / dt;
    let mut integrator: Box<dyn Traced> = match args[2].as_str() {
        "isotropic" => Box::new(
            BerendsenBarostat::with_compressibility(dt, pressure, tau, compressibility)
                .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
                .with_step_diagnostics(),
        ),
        "semi_isotropic" => Box::new(
            AnisoBerendsenBarostat::semi_isotropic_with_compressibility(
                dt,
                pressure,
                tau,
                compressibility,
            )
            .with_reference_linear_scaling()
            .with_constraint_policy(ConstraintPolicy::HydrogenBonds)
            .with_step_diagnostics(),
        ),
        _ => panic!("unknown coupling"),
    };
    let mut system = System::with_cell(UnitCell::cubic(40.0));
    let mut carbon = Particle::new("C");
    carbon.mass = 12.0;
    carbon.position = Vector3D::new(10.0, 10.0, 10.0);
    let mut hydrogen = Particle::new("H");
    hydrogen.mass = 1.0;
    hydrogen.position = Vector3D::new(10.8, 10.6, 10.0);
    let mut molecule = Molecule::new(carbon);
    molecule.add_particle_bonded_to(0, hydrogen);
    system.add_molecule(molecule);
    system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
    system.simulated_degrees_of_freedom = DegreesOfFreedom::Frozen(1);
    integrator.setup(&mut system);
    let mut frames = vec![snapshot(&system, 0, dt, integrator.trace().unwrap())];
    for step in 1..=3 {
        integrator.integrate(&mut system);
        frames.push(snapshot(&system, step, dt, integrator.trace().expect("invalid trace")));
    }
    println!(
        "{}",
        json!({"schema_version": 1, "dt_fs": dt, "coupling": args[2], "frames": frames})
    );
}
