// Gumol — BSD-3-Clause
//! Host-to-host pair force timing including copies. Both paths use neighbor lists.
//! GUMOL_REQUIRE_GPU=1 rejects missing CUDA; kernel failures always fail.
#![cfg(feature = "gpu")]

use criterion::{black_box, criterion_group, criterion_main, Criterion};
use gumol::compute::Forces;
use gumol::gpu::GpuAccelerator;

mod utils;

fn cpu_vs_gpu_forces(c: &mut Criterion) {
    let accelerator = match GpuAccelerator::new() {
        Ok(a) => Some(a),
        Err(e) => {
            assert_ne!(
                std::env::var("GUMOL_REQUIRE_GPU").as_deref(),
                Ok("1"),
                "CUDA required: {e}"
            );
            eprintln!("SKIPPED CUDA benchmark: {e}");
            None
        }
    };
    let mut group = c.benchmark_group("gpu_lj::force");
    group.sample_size(15);
    group.warm_up_time(std::time::Duration::from_secs(1));
    group.measurement_time(std::time::Duration::from_secs(3));
    for n in [1000, 10_000, 100_000] {
        let mut system = utils::make_lj_argon(n);
        system.enable_neighbor_list();
        let mut cpu = Vec::new();
        Forces.compute_into(&system, &mut cpu);
        group.bench_function(format!("cpu/{n}"), |b| {
            b.iter(|| {
                Forces.compute_into(&system, &mut cpu);
                black_box(&cpu);
            })
        });
        if let Some(accel) = &accelerator {
            let mut gpu = Vec::new();
            assert!(accel.compute_pair_forces_into(&system, &mut gpu).expect("CUDA warmup"));
            for (a, b) in cpu.iter().zip(&gpu) {
                assert!((*a - *b).norm() <= 1e-8 * (1.0 + a.norm()), "CPU/GPU force mismatch");
            }
            group.bench_function(format!("gpu/{n}"), |b| {
                b.iter(|| {
                    assert!(accel
                        .compute_pair_forces_into(&system, &mut gpu)
                        .expect("CUDA forces"));
                    black_box(&gpu);
                })
            });
        }
    }
    group.finish();
}

criterion_group!(gpu_lj, cpu_vs_gpu_forces);
criterion_main!(gpu_lj);
