# Experimental controlled Amber variable-cell capture and offline analysis

Add a separate opt-in controlled Amber execution profile owning a freshly
reconstructed input-bundle-bound Amber system, initialized velocities, the
experimental synchronized constrained barostat and seeded CSVR. The profile
must record its exact algorithm, constraint and coupling settings and a new
capture version; do not serialize it as an unconstrained recovery bundle or
claim restart support. Use bounded steps/atoms, classical Ewald, a finite
orthorhombic cell, one unwrapped TRR and explicit hydrogen-bond constraints.
The experimental pressure parameters are fixed to the previously studied
1.3 ps relaxation, 0.003 bar^-1 compressibility and 110/90 bar targets and
are diagnostic only. Reject inconsistent input, unsupported options,
invalid steps and failures before a completed record is published. Preserve
fixed-cell run/capture/analysis version semantics unchanged.

For this version, capture the final positions, velocities, cell, physical
clock and CSVR random state as bounded finite diagnostic state, together with
the recipe, input-bundle and settings identities. Verify the source bundle,
record and capture, all TRR frame metadata, each finite positive orthorhombic
frame cell against a per-frame binary64 cell trace captured from the owned
session, and the final cell/coordinates/velocities against the capture.
Record versioned segment and analysis cell policies. Apply each frame's cell
during offline analysis. Initially accept only explicitly acknowledged stored
coordinates; reject wrapping or reconstruction policies until their
variable-cell behavior has separate validation. Preserve prior formats and
require their fixed-cell checks unchanged. A source/analysis pin gives only
integrity and consistency, not producer authentication, scientific validity,
complete checkpoint/restart, atomicity under arbitrary I/O failure or
protection from uncontrolled concurrent writers.

Exercise successful seeded Amber capture, changed cell, offline Rg, wrong pins,
changed segment/analysis/source files, unsupported policy, invalid constraints,
controlled failure and prior fixed-cell regressions. Add a separate prospective
multi-seed constrained-CSVR comparison on interacting dimers against pinned
double GROMACS, without interpreting stochastic trajectory differences as
failures or a pass as membrane/production validation.
