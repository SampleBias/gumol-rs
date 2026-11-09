# Exploratory rigid-water diagnostic checkpoint

The [force investigation](walp23-rigid-force-diagnostic-20261109.json)
found that its largest raw force was on a water oxygen, while the largest
constraint-tangent force was on the peptide. Repeat that explicitly bounded
25-iteration diagnostic and save a **diagnostic-only** Amber restart if all
24,867 constraint distances have relative error at most 1e-4, all coordinates
and forces are finite, and the restrained energy decreases. Record raw and
projected force statistics. This follow-up has no force acceptance limit and
does not erase either failed 2,500 kJ/mol/nm force screen. It does not claim
minimizer convergence, physical preparation or equilibration. Verify all
constraints again after serialization before using the restart for a bounded
engineering check.

Keep the same 4 GiB virtual address-space cap and 180-second wall limit.
