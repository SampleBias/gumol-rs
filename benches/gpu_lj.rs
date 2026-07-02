// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! CPU vs GPU Lennard-Jones pair-force benchmarks.
//!
//! Run with: `cargo bench --features gpu --bench gpu_lj`
//! Skips GPU cases when no CUDA device is available.

#![cfg(feature = "gpu")]

use criterion::{criterion_group, criterion_main, Criterion};
use gumol::compute::{Compute, Forces};
use gumol::gpu::GpuAccelerator;

mod utils;

const GPU_SIZES: [usize; 3] = [500, 1000, 2000];

fn cpu_vs_gpu_forces(c: &mut Criterion) {
    let probe_system = utils::make_lj_argon(500);
    let accelerator = if GpuAccelerator::is_available() {
        match GpuAccelerator::new() {
            Ok(a) => match a.compute_pair_forces(&probe_system) {
                Ok(Some(_)) => Some(a),
                Ok(None) => {
                    eprintln!("gpu_lj: skip GPU benches (probe returned None)");
                    None
                }
                Err(e) => {
                    eprintln!("gpu_lj: skip GPU benches (probe failed: {e})");
                    None
                }
            },
            Err(e) => {
                eprintln!("gpu_lj: skip GPU benches (init failed: {e})");
                None
            }
        }
    } else {
        eprintln!("gpu_lj: skip GPU benches (no CUDA device)");
        None
    };

    let mut group = c.benchmark_group("gpu_lj::force");
    group.sample_size(15);

    for &n in &GPU_SIZES {
        let system = utils::make_lj_argon(n);

        group.bench_function(format!("cpu/{n}"), |b| {
            b.iter(|| {
                let _ = Forces.compute(&system);
            });
        });

        if let Some(ref accel) = accelerator {
            group.bench_function(format!("gpu/{n}"), |b| {
                b.iter(|| match accel.compute_pair_forces(&system) {
                    Ok(Some(_)) => {}
                    Ok(None) => panic!("GPU returned None for compatible LJ system"),
                    Err(e) => panic!("GPU pair forces failed: {e}"),
                });
            });
        }
    }

    group.finish();
}

criterion_group!(gpu_lj, cpu_vs_gpu_forces);
criterion_main!(gpu_lj);
