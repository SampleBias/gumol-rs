# Interacting constrained CSVR comparison with GROMACS

**Result: the targeted fixed-cell kinetic-energy comparison passed; production
and membrane validation remain open.** The [prospective protocol](CSVR_INTERACTING_GROMACS_PROTOCOL.md)
compared five independently seeded Gumol and pinned double-precision GROMACS
2024.5 trajectories of two constrained C–H dimers with shifted C–C
Lennard-Jones interactions. Each trajectory contributed 200 ps of sampled
kinetic energy after 40 ps equilibration. Numeric seeds do not imply identical
random streams or statistical independence, and the samples are correlated.

All 15 prespecified kinetic mean, variance and CDF checks passed. The pooled
mean K/(kBT) was 4.9412 for Gumol and 4.9994 for GROMACS; the respective
population variances were 4.9199 and 4.9276. Nonzero LJ energy occurred in
10,471 of 50,000 Gumol samples and 10,726 of 50,000 GROMACS samples, exceeding
the predeclared 500-sample sensitivity threshold. The
[machine-readable record](csvr-interacting-gromacs-reference.json) contains
per-seed summaries, all checks, source and binary hashes, commands, reference
warnings and temporary artifact hashes. Raw trajectories and energy files are
not stored in the repository; the referenced temporary files may be removed.

GROMACS reported the required 10 degrees of freedom, modular velocity Verlet,
LINCS and the expected warning about disabled COM removal. It also reported
the expected note that the automatic buffer tolerance is ignored because the
0.9 nm Verlet list is explicit. A seed-17 [setup run](CSVR_INTERACTING_GROMACS_SETUP.md)
preceded the final repeat; it is not held out. Investigation limits were
specified before that run and are not confidence intervals.

The [initial full comparison](csvr-interacting-initial-reference.json) also
passed. After the experimental Amber settings were consolidated into shared
constants, the comparison was repeated against the final source tree and
produced identical pooled statistics. This is a repeat of the same seeds, not
an independent held-out experiment.

This comparison covers a kinetic-energy marginal for a small interacting
fixed-cell system. It does not independently validate the experimental
pressure-coupled CSVR order, a sampled coordinate ensemble, membrane physics,
WALP23, the actual study systems or the completed application's independent
validation.
