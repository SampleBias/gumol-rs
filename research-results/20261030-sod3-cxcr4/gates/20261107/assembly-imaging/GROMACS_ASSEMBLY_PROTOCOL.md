# GROMACS multicomponent imaging comparison

Declared before running these comparisons. Use the two deterministic synthetic
cases in `fixtures/assembly_gromacs_reference.json`, a 20 Å orthorhombic cell,
two bonded atoms per molecule, equal masses of 12, and two coordinate frames.
The reference structure is an explicitly supplied whole first frame. No MD is
run and no scientific force field, biological assembly or production sampling
is implied.

With the recorded conda-forge GROMACS 2024.5 double-precision executable, run
`trjconv -pbc whole` followed by `trjconv -pbc cluster` on all atoms. Feed the
same wrapped coordinates, bonds, root and explicit links to Gumol's assembly
algorithm. The GROMACS cluster operation selects positions around an
iteratively updated cluster center; it does not enforce Gumol's explicit link
graph or its bounds. Equal masses make the selected-atom fit weighting
compatible for this fixture. Fit both methods to the same whole first frame.

For the compact **agreement** case, compare all atom positions relative to the
root, bond vectors and graph-link vectors, mass-weighted Rg, unweighted fitted
RMSD, and per-atom fitted population RMSF. The GRO file has 0.001 nm (0.01 Å)
coordinate precision. Before inspecting results, set componentwise coordinate,
bond and link-vector limits to `0.021` Å and observable limits to `0.02` Å;
these allow input/output quantization and text rounding and are diagnostic
software limits, not scientific criteria. Require two frames, the expected
atom order, finite values, a non-degenerate fit and the declared bounds. Do
not silently omit a metric if its GROMACS command or parser fails.

The **policy-probe** case uses three components arranged around the cell and a
star-shaped explicit graph. Record whether GROMACS and Gumol choose identical
relative images or differ by lattice translations, and whether the resulting
GROMACS images satisfy the explicit links. A root-relative difference over
`0.021` Å counts as different for this diagnostic. This is a diagnostic probe,
not a preselected claim that GROMACS must disagree; either outcome must be
reported. Do not compare incompatible observable definitions as a pass.

Record input and output hashes, executable identity and versions, exact
commands, coordinates or derived relative positions, differences and
limitations. Retain generated trajectories and executables only outside the
repository. This fixture does not test triclinic cells, a real SOD3/CXCR4
model, force fields, dynamics, sampling, SASA, continuous no-jump imaging or
the version 3 recorded-TRR path.

## Post-observation follow-up

In the first execution of the original star probe, the GROMACS RMSF output
contained non-finite values for five atoms, despite a zero exit code. Its two
frames differ by a rigid translation. This observation is retained; its cause
has not been established. After observing it, a separate
`fixtures/assembly_gromacs_followup.json` case was specified with a 0.1 Å
non-rigid displacement in the second frame. It keeps the original case and all
numerical tolerances unchanged. The follow-up is exploratory and must not be
presented as a prospectively fixed validation. The original probe's non-finite
RMSF must remain explicit in the result, and its RMSF is not a passing metric.
The comparison reports overall `partial` and exits nonzero while any probe
RMSF is non-finite; the agreement-case result is reported separately.
An additional post-observation `rmsf -nofit` run records whether GROMACS can
produce finite values without fitting on the same rigid probe. This includes
global translation, is not comparable to the requested fitted RMSF, and does
not by itself establish the cause of the non-finite fitted output.
