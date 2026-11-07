# Simultaneous component-center and atom image crossings

This post-observation follow-up is declared after the multiaxis representative
test passed. In the associated fixture, place both atoms of each of the three
components near its designated centered-cell plane: root x, component 1 y,
component 2 z. Keep the previous seeded 300 K capture, topology, selections,
20-frame schedule, observable limits and pinned decoder.

Run and verify an unwrapped calibration capture. As in the earlier diagnostic,
calculate each representative's midpoint shift for steps 10 and 11. Separately
calculate the partner atom's shift from its own recorded midpoint on the same
axis. Require each atom's displacement between those steps to exceed `1e-5` Å
in magnitude and each shift to be nonzero and at most `0.02` Å. Apply these
six single-axis adjustments exactly once, with no subsequent retuning. The
atoms may travel in opposite directions. Record the calibration and adjusted
input identities and both sets of shifts.

Capture the adjusted input using default and wrapped representations; check the
versioned records and captures and require identical captured state bundles.
For all six atoms, require a recorded wrapped jump greater than 29 Å on their
component's designated axis between steps 10 and 11, with the unwrapped
displacement below 0.1 Å. Independently reconstruct the default frames using
bounded bond/link enumeration and recorded masses. For each component, require
its mass-weighted center to lie on opposite sides of +15 Å at those same two
steps, with each center at least `1e-8` Å from the plane. Report movement
directions, margins and any missing or mistimed events;
do not infer a component-center crossing solely from atom jumps.

Analyze the wrapped recorded trajectory through version-3 offline assembly
analysis and verify the four local digest pins. Compare all three selections'
Rg, fitted RMSD and centered RMSF against the independent decoded trajectory
reference under the previous `5e-7` Å observable and `1e-8` ps time limits.
Report partial status for any missed atom or center crossing. Preserve the
earlier representative-only evidence separately. This calibrated synthetic
test is not no-jump tracking, independent dynamics, or study validation; locally
calculated pins are not authentication. Keep generated trajectories outside
the repository.
