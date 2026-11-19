# Constraint-order candidate: full-membrane pressure protocol

Use the isolated ordering candidate on the previously saved fresh POPC and
WALP states, without reclassifying those states as exact restarts or
equilibrated membranes. Verify the physical inputs and saved frame hashes
against the retained fresh-pressure and matched-trajectory manifests; verify
the candidate source, example and binaries and the independent reference
ingredients. Record all pins, versions and failures in a new output tree.

Run the candidate `phase2_membrane_pressure` once per system on the same
saved state and settings used by the original fresh-pressure comparison. Use
the unchanged [force-route protocol](recovery-membrane-pressure-protocol-v1.json):
one CPU worker, 6 GiB child address-space, 300 seconds per native and 1,800
seconds per independent reference mesh, coarse and fine OpenMM Reference
meshes, and the original two finite strains and cutoff-crossing correction.
Use the previously measured analytic dispersion-convention difference scaled
by inverse volume squared, preserving both unadjusted and adjusted pressures.

Require all native and mesh-convergence force components to satisfy the
original absolute-plus-relative limits, both saved geometry errors to be at
most `1e-4`, and all three pressure axes to pass the unchanged pressure,
strain-convergence and mesh-convergence limits. Record every axis, each
force-failure count and all raw and corrected pressure values. Any failed or
incomplete case stays failed or unresolved; neither an analytic convention
adjustment nor a later retry replaces an earlier failure.

The independent reference reconstructs whole molecules, molecular momenta and
finite-strain forces on the candidate's actual post-setup state. It checks a
specified local force-route molecular pressure, not thermodynamic pressure of
the discontinuous cutoff, a separately propagated pressure trajectory,
pressure-coupled equilibrium, other cell shapes or full Phase 2 acceptance.
