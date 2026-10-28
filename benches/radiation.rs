// Gumol — BSD-3-Clause
//! Wigner–Seitz analysis scaling, including index construction.
use criterion::{black_box, criterion_group, criterion_main, Criterion, SamplingMode};
use gumol::sim::radiation::DamageAnalysis;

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
    }
    group.finish();
}

criterion_group! {
    name = radiation;
    config = Criterion::default().sample_size(10).warm_up_time(std::time::Duration::from_secs(1)).measurement_time(std::time::Duration::from_secs(2));
    targets = damage_scaling
}
criterion_main!(radiation);
