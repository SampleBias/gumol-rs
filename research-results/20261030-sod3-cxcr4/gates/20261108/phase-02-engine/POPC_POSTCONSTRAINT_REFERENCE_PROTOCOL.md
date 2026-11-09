# Cropped POPC post-constraint energy and force reference

Extend the single-step compatibility check to the same three related cropped
POPC/water Amber configurations previously used for PME tests (seeds
13061, 13079 and 13093). Use the actual current CPU Amber importer, explicit
order-6 PME, 0.5 Å spacing, 10 Å cutoff and requested accuracy 1e-9. Prepare
the molecular-scaling experimental integrator's constraints and save the
post-setup positions, initial energy and all force components before one
0.1 fs monitored compatibility step. Keep raw arrays transient.

Independently evaluate those exact saved positions with OpenMM Reference,
using its Amber topology reader, direct Ewald at 1e-9 and 1e-10 requested
accuracy, 1 nm cutoff, no dispersion correction, periodic exception
handling, no generated constraints and flexible water. Require the two
reference calculations to agree and the repository energy to agree with the
1e-10 result within `0.01 + 1e-5*|E_ref|` kJ/mol; each force component must
agree within `0.01 + 1e-4*|F_ref|` kJ/mol/nm. Verify 8,273 finite particles,
all force components, original fixture hashes, active constraints and the
completed monitored step. Bound each calculation to one CPU thread, 2 GiB
address space and 120 s wall time. Record errors, settings, versions, hashes,
resource use, warnings and all failures.

The configurations share one cropped preparation and the same Amber
topology between engines. This is an independent energy/force evaluation,
not an independent force-field conversion, pressure/virial, membrane
equilibration, GPU path, or production ensemble validation.
