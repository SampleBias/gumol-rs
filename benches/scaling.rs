// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

use criterion::{criterion_group, criterion_main, BatchSize, Criterion, SamplingMode};
use gumol::compute::{Compute, Forces};
use gumol::{Ewald, Vector3D, Wolf};

mod utils;

fn configure_criterion() -> Criterion {
    Criterion::default()
        .sample_size(20)
        .warm_up_time(std::time::Duration::from_secs(1))
        .measurement_time(std::time::Duration::from_secs(3))
        .with_output_color(true)
}

fn lj_neighbor_scaling(c: &mut Criterion) {
    let mut group = c.benchmark_group("scaling::lj::force");
    group.sampling_mode(SamplingMode::Flat);

    for &n in &utils::SCALING_SIZES {
        let mut system_naive = utils::make_lj_argon(n);
        system_naive.clear_neighbor_list();
        group.bench_function(format!("naive/{n}"), |b| {
            b.iter(|| {
                let _ = Forces.compute(&system_naive);
            });
        });

        let mut system_nl = utils::make_lj_argon(n);
        system_nl.enable_neighbor_list();
        group.bench_function(format!("neighbor_list/{n}"), |b| {
            b.iter(|| {
                let _ = Forces.compute(&system_nl);
            });
        });
    }

    group.finish();
}

fn wolf_path_scaling(c: &mut Criterion) {
    let wolf = Wolf::new(9.0);
    let mut group = c.benchmark_group("scaling::wolf::force");
    group.sampling_mode(SamplingMode::Flat);

    for &n in &utils::SCALING_SIZES {
        let system = utils::make_charged_lattice(n);

        group.bench_function(format!("direct/{n}"), |b| {
            b.iter_batched_ref(
                || vec![Vector3D::zero(); system.size()],
                |forces| wolf.forces_direct(&system, forces),
                BatchSize::SmallInput,
            );
        });

        group.bench_function(format!("cell_list/{n}"), |b| {
            b.iter_batched_ref(
                || vec![Vector3D::zero(); system.size()],
                |forces| wolf.forces_with_neighbor_list(&system, forces),
                BatchSize::SmallInput,
            );
        });
    }

    group.finish();
}

fn ewald_real_space_scaling(c: &mut Criterion) {
    let ewald = Ewald::new(8.0, 7, None);
    let mut group = c.benchmark_group("scaling::ewald::real_space_force");
    group.sampling_mode(SamplingMode::Flat);

    for &n in &utils::SCALING_SIZES {
        let system = utils::make_charged_lattice(n);

        group.bench_function(format!("direct/{n}"), |b| {
            b.iter_batched_ref(
                || vec![Vector3D::zero(); system.size()],
                |forces| ewald.real_space_forces_direct(&system, forces),
                BatchSize::SmallInput,
            );
        });

        group.bench_function(format!("neighbor_list/{n}"), |b| {
            b.iter_batched_ref(
                || vec![Vector3D::zero(); system.size()],
                |forces| ewald.real_space_forces_with_neighbor_list(&system, forces),
                BatchSize::SmallInput,
            );
        });
    }

    group.finish();
}

criterion_group! {
    name = scaling;
    config = configure_criterion();
    targets = lj_neighbor_scaling, wolf_path_scaling, ewald_real_space_scaling
}
criterion_main!(scaling);
