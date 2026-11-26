// Gumol — BSD license
pub(super) fn box_lengths(
    frame: &chemfiles::Frame,
) -> Result<[f64; 3], Box<dyn std::error::Error>> {
    let matrix = frame.cell().matrix();
    let lengths = frame.cell().lengths();
    if lengths.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err("invalid TRR cell lengths".into());
    }
    for (i, row) in matrix.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            // The TRR writer constructs right angles using cos(pi/2).
            if !x.is_finite()
                || (i == j && x <= 0.)
                || (i != j && x.abs() > 4. * f64::EPSILON * lengths[j])
            {
                return Err("expected an axis-aligned orthorhombic TRR cell".into());
            }
        }
    }
    Ok(lengths)
}
