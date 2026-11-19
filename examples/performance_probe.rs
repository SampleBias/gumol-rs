// Gumol — BSD-3-Clause
//! Deterministic synthetic performance probes, not parameterized scientific studies.
//! Run with --help. All timings are wall time; use Nsight for CUDA kernel timing.

use clap::{Arg, ArgAction, Command};
use gumol::{
    LennardJones, Molecule, PairInteraction, PairPotential, Particle, PotentialSpline, System,
    UnitCell, Vector3D, Wolf, ZBL,
};
use gumol_sim::md::{AdaptiveTimestep, Control, ElectronicStopping, Integrator, VelocityVerlet};
use gumol_sim::radiation::DamageAnalysis;
use std::time::Instant;

fn make_system(n: usize, workload: &str) -> System {
    let side = (n as f64).cbrt().ceil() as usize;
    let mut system = System::with_cell(UnitCell::cubic(side as f64 * 4.0 + 2.0));
    for i in 0..n {
        let name = if workload == "cascade" && i % 2 == 1 {
            "Ne"
        } else {
            "Ar"
        };
        let mut particle = Particle::with_position(
            name,
            Vector3D::new(
                (i % side) as f64 * 4.0 + 0.01 * (i % 5) as f64,
                (i / side % side) as f64 * 4.0,
                (i / side / side) as f64 * 4.0,
            ),
        );
        particle.velocity = Vector3D::new(0.001 * ((i % 7) as f64 - 3.0), 0.0, 0.0);
        if workload == "charged" {
            particle.charge = if i % 2 == 0 { 1.0 } else { -1.0 };
        }
        system.add_molecule(Molecule::new(particle));
    }
    for (names, z, epsilon) in [
        (("Ar", "Ar"), (18, 18), 1.0),
        (("Ar", "Ne"), (18, 10), 0.7),
        (("Ne", "Ne"), (10, 10), 0.3),
    ] {
        let lj = LennardJones {
            sigma: 3.0,
            epsilon,
        };
        let potential: Box<dyn PairPotential> = if workload == "cascade" {
            Box::new(PotentialSpline::new(Box::new(ZBL::new(z.0, z.1)), Box::new(lj), 1.0, 2.5))
        } else {
            Box::new(lj)
        };
        system.set_pair_potential(names, PairInteraction::new(potential, 5.0));
    }
    if workload == "charged" {
        system.set_coulomb_potential(Box::new(Wolf::new(5.0)));
    }
    if workload == "cascade" {
        system.particles_mut().velocity[n / 2][0] = 1.0;
    }
    system.enable_neighbor_list();
    system
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Command::new("performance_probe")
        .about("Synthetic FP64 benchmark; not a scientifically parameterized cascade")
        .arg(
            Arg::new("atoms")
                .long("atoms")
                .default_value("1000")
                .value_parser(clap::value_parser!(usize)),
        )
        .arg(
            Arg::new("steps")
                .long("steps")
                .default_value("100")
                .value_parser(clap::value_parser!(usize)),
        )
        .arg(
            Arg::new("workload")
                .long("workload")
                .default_value("lj")
                .value_parser(["lj", "cascade", "charged"]),
        )
        .arg(Arg::new("require-gpu").long("require-gpu").action(ArgAction::SetTrue))
        .arg(
            Arg::new("output-frequency")
                .long("output-frequency")
                .default_value("0")
                .value_parser(clap::value_parser!(usize)),
        )
        .get_matches();
    let n = *args.get_one::<usize>("atoms").unwrap();
    let steps = *args.get_one::<usize>("steps").unwrap();
    let frequency = *args.get_one::<usize>("output-frequency").unwrap();
    let workload = args.get_one::<String>("workload").unwrap();
    let use_gpu = args.get_flag("require-gpu");
    if n < 27 || steps == 0 {
        return Err("require at least 27 atoms and one step".into());
    }
    if workload == "charged" && !n.is_multiple_of(2) {
        return Err("charged probe requires an even atom count".into());
    }
    #[cfg(not(feature = "gpu"))]
    if use_gpu {
        return Err("rebuild with --features gpu".into());
    }
    let startup = Instant::now();
    let mut system = make_system(n, workload);
    system.check();
    let damage = DamageAnalysis::new(&system);
    let startup_ms = startup.elapsed().as_secs_f64() * 1000.0;

    let gpu_init = Instant::now();
    #[cfg(feature = "gpu")]
    let gpu_stats = if use_gpu {
        let provider = gumol::gpu::GpuForceProvider::new(gumol::gpu::GpuAccelerator::new()?)
            .with_strict_mode(true);
        let stats = provider.stats();
        system.set_force_provider(std::sync::Arc::new(provider));
        Some(stats)
    } else {
        None
    };

    let gpu_init_ms = gpu_init.elapsed().as_secs_f64() * 1000.0;

    let warmup = Instant::now();
    let mut cpu = Vec::new();
    gumol::compute::Forces.compute_into(&system, &mut cpu);
    let actual = system.forces();
    let max_force_error =
        actual.iter().zip(&cpu).map(|(a, b)| (*a - *b).norm()).fold(0.0, f64::max);
    for (a, b) in actual.iter().zip(&cpu) {
        if !a.norm2().is_finite() || (*a - *b).norm() > 1e-8 * (1.0 + b.norm()) {
            return Err("CPU/GPU force mismatch".into());
        }
    }
    let mut verlet = VelocityVerlet::new(0.01);
    let mut adaptive = AdaptiveTimestep::new(0.01, 0.00001, 0.03);
    let mut stopping = ElectronicStopping::with_timestep(0.001, 0.0, 0.01);
    if workload == "cascade" {
        adaptive.setup(&mut system);
    } else {
        verlet.setup(&mut system);
    }
    let initial_energy = system.total_energy();
    let warmup_ms = warmup.elapsed().as_secs_f64() * 1000.0;
    let timer = Instant::now();
    let mut physical_fs = 0.0;
    let mut output_ms = 0.0;
    let mut rebuilds = 0;
    let mut generation = system.neighbor_list().unwrap().generation();
    for step in 0..steps {
        if workload == "cascade" {
            adaptive.integrate(&mut system);
            physical_fs += adaptive.current_dt();
            stopping.set_timestep(adaptive.current_dt());
            stopping.control(&mut system);
        } else {
            verlet.integrate(&mut system);
            physical_fs += 0.01;
        }
        system.step += 1;
        system.update_neighbor_list();
        let next = system.neighbor_list().unwrap().generation();
        rebuilds += usize::from(next != generation);
        generation = next;
        if frequency > 0 && step % frequency == 0 {
            let output_timer = Instant::now();
            std::hint::black_box((system.total_energy(), system.virial()));
            output_ms += output_timer.elapsed().as_secs_f64() * 1000.0;
        }
    }
    let elapsed_ms = timer.elapsed().as_secs_f64() * 1000.0;
    let analysis_timer = Instant::now();
    let defects = if workload == "cascade" {
        damage.analyze(&system).frenkel_pairs
    } else {
        0
    };
    let analysis_ms = analysis_timer.elapsed().as_secs_f64() * 1000.0;
    let final_energy = system.total_energy();
    if !final_energy.is_finite() {
        return Err("non-finite final energy".into());
    }
    #[cfg(feature = "gpu")]
    let (gpu_calls, fallbacks, gpu_errors) = gpu_stats.as_ref().map_or((0, 0, 0), |s| s.snapshot());
    #[cfg(not(feature = "gpu"))]
    let (gpu_calls, fallbacks, gpu_errors) = (0, 0, 0);
    if use_gpu && (gpu_calls == 0 || fallbacks != 0 || gpu_errors != 0) {
        return Err("GPU execution requirement failed".into());
    }
    let total_ms = startup.elapsed().as_secs_f64() * 1000.0;
    println!("{{\"schema_version\":1,\"synthetic\":true,\"workload\":\"{workload}\",\"atoms\":{n},\"steps\":{steps},\"gpu_requested\":{use_gpu},\"gpu_force_calls\":{gpu_calls},\"gpu_fallback_calls\":{fallbacks},\"startup_ms\":{startup_ms},\"warmup_ms\":{warmup_ms},\"gpu_init_ms\":{gpu_init_ms},\"total_ms\":{total_ms},\"gpu_errors\":{gpu_errors},\"elapsed_ms\":{elapsed_ms},\"observable_ms\":{output_ms},\"analysis_ms\":{analysis_ms},\"physical_fs\":{physical_fs},\"neighbor_rebuilds\":{rebuilds},\"initial_energy\":{initial_energy},\"final_energy\":{final_energy},\"max_force_error\":{max_force_error},\"frenkel_pairs\":{defects}}}");
    Ok(())
}
