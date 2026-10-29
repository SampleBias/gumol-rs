// Gumol — BSD-3-Clause
//! Wigner–Seitz analysis scaling, including index construction.
use criterion::{black_box, criterion_group, criterion_main, Criterion, SamplingMode};
use gumol::sim::radiation::DamageAnalysis;
use gumol::UnitCell;

mod utils;

fn damage_scaling(c: &mut Criterion) {
    let mut group = c.benchmark_group("radiation::damage");
    group.sampling_mode(SamplingMode::Flat);
    for n in [500, 2_000, 5_000, 10_000] {
        let system = utils::make_lj_argon(n);
        let analysis = DamageAnalysis::new(&system);
        group.bench_function(format!("orthorhombic/{n}"), |b| {
            b.iter(|| black_box(analysis.analyze(black_box(&system))));
        });

        let mut tilted = system.clone();
        let length = system.cell.a();
        tilted.cell = UnitCell::triclinic(length, length, length, 75.0, 80.0, 70.0);
        let cell = tilted.cell;
        for position in tilted.particles_mut().position.iter_mut() {
            *position = cell.cartesian(&(*position / length));
        }
        let analysis = DamageAnalysis::new(&tilted);
        for (i, position) in tilted.particles_mut().position.iter_mut().enumerate() {
            position[0] += (i % 7) as f64 * 0.03;
        }
        group.bench_function(format!("triclinic/{n}"), |b| {
            b.iter(|| black_box(analysis.analyze(black_box(&tilted))));
        });
    }
    group.finish();
}

criterion_group! {
    name = radiation;
    config = Criterion::default().sample_size(10).warm_up_time(std::time::Duration::from_secs(1)).measurement_time(std::time::Duration::from_secs(2));
    targets = damage_scaling
}
criterion_main!(radiation);
