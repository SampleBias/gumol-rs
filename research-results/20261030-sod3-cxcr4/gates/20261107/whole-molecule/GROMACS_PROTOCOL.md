# Independent whole-molecule comparison protocol

Declared before running this comparison. Scope: the existing deterministic,
two-frame `fixtures/whole_molecule_reference.json` four-atom ring in a fixed
orthorhombic cell. This is an observable and coordinate-processing diagnostic,
not a force-field or molecular dynamics validation. No random seed is used.

Generate a GROMACS topology with the same masses and connectivity and feed the
two wrapped frames to `gmx trjconv -pbc whole`. Compare the resulting bond
vectors to Gumol's reconstructed vectors; use vectors because reconstruction may
place a whole component in a different periodic image. Compare mass-weighted
radius of gyration per frame using `gmx gyrate`. Where the installed reference
supports an explicitly unweighted rotational/translational fit, compare fitted
RMSD to the first reconstructed frame with `gmx rms`; otherwise report that
comparison as open. Preserve the input and executable identities, commands,
versions and differences in a machine-readable result.

GRO coordinates are in nm and the standard three-decimal representation rounds
each Cartesian component to 0.001 nm (0.01 Å). Before observing results, set the
maximum absolute component difference of bond vectors to **0.011 Å**, and the
maximum absolute difference of each Rg and fitted RMSD value to **0.02 Å**.
These fixture tolerances include coordinate quantization and text output
rounding, and are not scientific acceptance limits. Record the actual output
precision and avoid rounding a missing or non-finite measurement into a pass.

Use the previously documented conda-forge GROMACS 2024.5 double-precision
build, with package hashes from
[`gromacs-environment.json`](../../20261105/final-push/gromacs-environment.json).
Validate package bytes before installation, record actual executable hashes and
`gmx --version`, and do not substitute an unrecorded build. If the reference
environment cannot be restored, leave the comparison open. This protocol does
not cover triclinic cells, multiple molecules, SASA, study models, dynamics,
force fields, or production readiness.
