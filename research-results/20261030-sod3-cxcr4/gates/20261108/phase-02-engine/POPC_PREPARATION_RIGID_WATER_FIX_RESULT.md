# Cropped POPC preparation rigid-water fix

The reusable [preparation script](../../../prepare_popc_smoke_patch.py)
now explicitly reconstructs water H–H constraints from each water's O–H
targets and angle, checks all constrained distances after minimization, and
checks them again after serializing the restart. The original script is
preserved as [prior evidence](prepare-popc-before-rigid-water-fix.py.txt).

On the pinned full source input, the corrected [fixture run](popc-rigid-preparation-fix-20261109.json)
completed in 136.8 seconds with 533,592 KiB peak host RSS. It contained 34
lipids and 1,239 waters; all 1,239 H–H constraints were added for 6,505 total
constraints. An independent reconstruction and read-back found a maximum
relative constraint error of 8.53e-6. The force, energy and heavy-atom
separation checks also passed their stated coarse bounds.

The corrected fixture then completed a [ten-step GPU compatibility check](popc-rigid-fixture-gpu-smoke-20261109.json)
with all 6,505 constraints monitored and 11 device pair and Coulomb
evaluations without fallback. Temperature fell from 303.15 to 295.63 K over
the 1 fs diagnostic, while pressures remained strongly anisotropic. The run
took 29.7 seconds and used 683,056 KiB peak host RSS; peak VRAM was not
measured. These values do not establish an equilibrated membrane.

This is a cropped engineering fixture. Its initial energy was extremely high
because of the artificial crop, and a bounded minimization and geometry check
do not establish equilibration, a physical membrane or production sampling.
The fixture is retained in the ignored `dev_archive/generated/` directory and
its topology and restart are hashed in the machine-readable record.
