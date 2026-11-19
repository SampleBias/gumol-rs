// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Test-only bounded nearest-lattice candidate. It does not change engine physics.

use gumol_core::{CellShape, UnitCell, Vector3D};

// Bounds are diagnostic policy, not a general triclinic support claim.
fn candidate(cell: &UnitCell, displacement: Vector3D) -> Result<Vector3D, &'static str> {
    if cell.shape() == CellShape::Infinite {
        return Err("non-periodic cell");
    }
    let heights = cell.lengths();
    let scale = cell.a().max(cell.b()).max(cell.c());
    if !scale.is_finite()
        || scale <= 0.0
        || (0..3).any(|i| !heights[i].is_finite() || heights[i] / scale < 0.05)
    {
        return Err("cell outside diagnostic conditioning bound");
    }
    let fractional = cell.fractional(&displacement);
    if (0..3).any(|i| !fractional[i].is_finite() || fractional[i].abs() > 10_000.0) {
        return Err("invalid fractional displacement");
    }
    let initial = Vector3D::new(
        fractional[0] - fractional[0].round(),
        fractional[1] - fractional[1].round(),
        fractional[2] - fractional[2].round(),
    );
    let radius = cell.cartesian(&initial).norm();
    if !radius.is_finite() {
        return Err("non-finite initial image");
    }
    let mut low = [0i64; 3];
    let mut high = [0i64; 3];
    let mut count = 1u64;
    for axis in 0..3 {
        let extent = radius / heights[axis];
        let guard = 1e-10 * (1.0 + fractional[axis].abs() + extent);
        low[axis] = (fractional[axis] - extent - guard).ceil() as i64;
        high[axis] = (fractional[axis] + extent + guard).floor() as i64;
        count = count
            .checked_mul((high[axis] - low[axis] + 1) as u64)
            .ok_or("candidate count overflow")?;
    }
    if count > 100_000 {
        return Err("candidate search exceeds diagnostic bound");
    }
    let mut best = None;
    let mut best_d2 = f64::INFINITY;
    let mut tied = false;
    for i in low[0]..=high[0] {
        for j in low[1]..=high[1] {
            for k in low[2]..=high[2] {
                let v = cell.cartesian(&Vector3D::new(
                    fractional[0] - i as f64,
                    fractional[1] - j as f64,
                    fractional[2] - k as f64,
                ));
                let d2 = v.norm2();
                if !d2.is_finite() {
                    return Err("non-finite candidate distance");
                }
                let margin = 128.0 * f64::EPSILON * d2.max(best_d2.min(f64::MAX)).max(1.0);
                if best.is_none() || d2 < best_d2 - margin {
                    best = Some(v);
                    best_d2 = d2;
                    tied = false;
                } else if (d2 - best_d2).abs() <= margin {
                    tied = true;
                }
            }
        }
    }
    if tied {
        return Err("ambiguous nearest image");
    }
    best.ok_or("no lattice candidates")
}

fn exhaustive(cell: &UnitCell, displacement: Vector3D) -> f64 {
    let mut best = f64::INFINITY;
    // Independent test oracle: explicit Cartesian lattice translations.
    for i in -8..=8 {
        for j in -8..=8 {
            for k in -8..=8 {
                let shift =
                    cell.cartesian(&Vector3D::new(f64::from(i), f64::from(j), f64::from(k)));
                best = best.min((displacement - shift).norm());
            }
        }
    }
    best
}

#[test]
fn bounded_candidate_matches_independent_cartesian_enumeration() {
    let skew = UnitCell::triclinic(
        10.0,
        97.0_f64.sqrt(),
        10.0,
        90.0,
        90.0,
        4.0_f64.atan2(9.0).to_degrees(),
    );
    let cell_cases = [
        UnitCell::cubic(10.0),
        UnitCell::triclinic(12.0, 11.0, 9.0, 75.0, 80.0, 70.0),
        skew,
    ];
    for cell in cell_cases {
        for i in 0..24 {
            let f = Vector3D::new(
                f64::from(i * 13 % 47) / 17.0 - 1.2,
                f64::from(i * 19 % 53) / 23.0 - 0.9,
                f64::from(i * 11 % 43) / 19.0 - 0.8,
            );
            let displacement = cell.cartesian(&f);
            let actual = candidate(&cell, displacement).unwrap().norm();
            let expected = exhaustive(&cell, displacement);
            assert!((actual - expected).abs() < 1e-9, "{actual} vs {expected}");
        }
    }
    let displacement = skew.cartesian(&Vector3D::new(0.49, 0.49, 0.0));
    assert!(
        (candidate(&skew, displacement).unwrap().norm() - 2.063_419_492_008_350_6).abs() < 1e-9
    );
}

#[test]
fn bounded_candidate_rejects_ties_and_unsupported_inputs() {
    let cell = UnitCell::cubic(10.0);
    assert!(candidate(&cell, Vector3D::new(5.0, 0.0, 0.0)).is_err());
    assert!(candidate(&cell, Vector3D::new(f64::NAN, 0.0, 0.0)).is_err());
    assert!(candidate(&cell, Vector3D::new(200_000.0, 0.0, 0.0)).is_err());
    let near_singular = UnitCell::triclinic(10.0, 10.0, 10.0, 90.0, 90.0, 0.01);
    assert!(candidate(&near_singular, Vector3D::new(1.0, 1.0, 1.0)).is_err());
}
