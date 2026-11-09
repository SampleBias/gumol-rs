# WALP23/POPC rigid-water correction

The [water import audit](rigid-water-audit-serialization-followup-20261109.json)
found that the prior OpenMM Amber system lacked all 5,109 water H–H
constraints. Its earlier restart checks covered 19,758 constraints, not rigid
water; all 5,109 water H–H distances in the last previously saved restart
exceeded the 1e-4 relative geometry limit. Gumol's corresponding model has
24,867 constraints. The previous [preparation result](WALP23_POPC_PREPARATION_RESULT.md)
has been corrected rather than silently relabeled.
The same issue was independently found in the [three cropped POPC fixtures](cropped-popc-water-audit-20261109.json),
each missing 1,239 H–H constraints in its OpenMM preparation.

Adding the missing H–H constraints from the audited O–H and angle targets
produced the matching count. Two corrected minimization attempts decreased
energy and met geometry checks but failed their predeclared 2,500 kJ/mol/nm
raw-force screen, at 2,611 and 2,613 kJ/mol/nm respectively. They produced
no accepted restart. A separate [force investigation](walp23-rigid-force-diagnostic-20261109.json)
found its largest raw force on a water oxygen; after a mass-weighted
constraint-tangent projection, its largest force was on the peptide. This
investigation does not prove convergence. OpenMM describes its constrained
minimizer and force-based stopping tolerance in the [LocalEnergyMinimizer
documentation](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LocalEnergyMinimizer.html).

A repeated 25-iteration diagnostic exported a checkpoint with no force
acceptance claim. Its [read-back](walp23-rigid-checkpoint-readback-20261109.json)
verified all 24,867 constrained distances after serialization, with maximum
relative error 2.57e-6. The checkpoint is retained and hashed in the ignored
`dev_archive/generated/walp23-rigid-diagnostic-checkpoint-20261109/`
directory. It remains exploratory, restrained and unequilibrated; it is not
a scientifically accepted membrane preparation.

One 0.1 fs [device-required compatibility step](walp23-rigid-gpu-step-20261109.json)
completed on the GTX 1650 with all 24,867 constraints monitored and two pair
and two Coulomb evaluations without fallback. Its instantaneous pressures
were approximately −3,760, −3,805 and −4,045 bar, and the run took 55.0
seconds with 1,678,280 KiB peak host RSS; peak GPU memory was not measured.
This is not an independent pressure reference or evidence of equilibration,
longer-term stability, correct sampling or production throughput.
