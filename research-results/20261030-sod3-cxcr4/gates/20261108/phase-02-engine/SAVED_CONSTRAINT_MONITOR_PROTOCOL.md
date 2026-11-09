# Experimental saved-state constraint monitoring

The four-case GROMACS comparison found sampled postscale bond errors up to
1.84e-5 nm. At 0.109 nm this exceeds the existing 1e-4 relative position
monitor threshold at 2 fs, even though both engines' pressure traces agree.
The existing monitor runs when positions are projected before scaling.

Add an explicitly opt-in monitor to the experimental synchronized barostat
that checks all active constraint distances immediately after cell and
coordinate scaling using the existing periodic-image and tolerance logic.
The default must remain off. On error return the constraint error, invalidate
the experimental step as its existing error contract specifies, and do not
claim rollback: the state can already have been modified. Do not add another
projection, alter pressure, change scientific defaults or label this a
production-ready integrator.

Test a 1 fs dimer case below the existing threshold, a 2 fs case above it,
the same 2 fs case with monitoring disabled, and failure invalidation. Retain
source snapshots pinned by the preceding GROMACS record. Repeat the unchanged
four-case GROMACS comparison with the new monitor left off, under the same
settings and limits, in a separate report. A pass establishes a diagnostic
guard and no observed change in that comparison, not physical pressure or
membrane validation.
