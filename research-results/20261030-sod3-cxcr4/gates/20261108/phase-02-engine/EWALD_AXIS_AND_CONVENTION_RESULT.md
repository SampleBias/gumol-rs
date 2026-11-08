# Axis-permuted Ewald and post-scaling convention results

The axis-permutation study **failed** for both the existing Ewald solver and
the previously tested long-axis diagnostic. The independent references passed
their checks. A complete discrete post-scaling convention is now specified as
a research proposal, and its isolated dimer projection and ledger identities
passed; the pressure convention is **not physically validated or implemented**.
Phase 2, membrane benchmarks and production remain open. Reviewer selection
remains deferred.

## Ewald axis permutations

The [prospective protocol](EWALD_AXIS_AND_CONVENTION_PROTOCOL.md) specified two
neutral two-charge configurations in a 31 × 33 × 80 Å cell, six axis
permutations and two nominal accuracies: 24 configurations and 48 Gumol arm
evaluations. The independent symmetric NumPy sums converged between reciprocal
limits 48 and 56, with maximum changes of 1.8×10⁻¹³ kJ/mol and
3.5×10⁻¹³ kJ/mol/nm. All 24 agreed with an independently constructed OpenMM
direct-Ewald reference within the specified energy and force bounds. These are
small static synthetic systems, not force-field or application validation.

| Arm and nominal accuracy | Cases failing OpenMM bounds | Largest permutation energy difference (kJ/mol) | Largest rotated-back force-component difference (kJ/mol/nm) |
| --- | ---: | ---: | ---: |
| Existing, 1e-5 | 12 / 12 | 7.035 | 6.467 |
| Existing, 1e-7 | 12 / 12 | 1.586 | 9.204 |
| Previous long-axis control, 1e-5 | 12 / 12 | 0.137 | 0.869 |
| Previous long-axis control, 1e-7 | 0 / 12 | 0.000716 | 0.00630 |

The prespecified axis limits were 1e-8 kJ/mol and 1e-7 kJ/mol/nm; all eight
arm/configuration/accuracy groups failed at least one. The tight long-axis
control passed the looser OpenMM comparison in these cases but **still failed
the axis limits**. Changing the parameter estimate alone is therefore not an
accepted correction.

The [post-hoc vector audit](ewald-axis-vector-audit.json) independently
reconstructed all 48 finite sums to within 1.1×10⁻¹² kJ/mol and
1.0×10⁻¹² kJ/mol/nm. Rotating their integer vectors back to common axes exposed
different finite sets. In a second [post-hoc boundary control](ewald-axis-boundary-audit.json),
removing vectors with a coordinate at the asymmetric index boundary made the
rotated sets identical and their energies and forces agree to about 1.2×10⁻¹³
and 3.5×10⁻¹³, respectively. This identifies the tested orientation effect
with the finite boundary selection. Removing boundary vectors is an analytical
control, **not** an accuracy fix; reciprocal-range convergence and efficient
per-axis bounds still need a separately specified design and tests.

The full [axis comparison](ewald-axis-permutations.json) records every result,
failed criterion, reference and input hash. [GROMACS documents](https://manual.gromacs.org/documentation/2024.0/user-guide/mdp-options.html)
reciprocal-space limits by direction; that is background, not validation of
any particular Gumol algorithm.

## Proposed post-scaling impulse convention

[Version 1 of the proposed convention](POSTSCALE_IMPULSE_CONVENTION_V1.md)
specifies whole-molecule images, mass-metric position and velocity projection,
the impulses and lever arms at each stage, a first step with identity scaling,
and pressure feedback from the previous completed step. It has no thermostat
or restart claim. The proposed pressure combines endpoint kinetic and physical
virials with interval-averaged constraint moments; that timing is an explicit
choice requiring independent derivation and validation, not a claim that it
matches GROMACS or samples an NPT ensemble.

In 12 standalone dimer cases, independently evaluated OpenMM position and
velocity projections agreed with the closed-form construction to at most
5.6×10⁻¹⁴ nm and 3.9×10⁻¹³ nm/ps. The [record](postscale-convention-dimer-identities.json)
also includes periodic-image, translation, axis and constraint checks. A
separate [post-hoc ledger audit](postscale-ledger-identities.json) passed
linear and angular impulse and defined virtual-work identities, with nonzero
corrections exercised. OpenMM independently checked the projections; the
pressure moment used the proposed formula in both calculations, so these
results do **not** independently validate pressure or the complete time step.
Rigid water, coupled constraints, physical forces, virials, timestep
convergence and reference-engine timing remain untested for this convention.

The numerical helper tests, including a finite-difference energy/force check
and a charge-sensitivity control, passed. Exact probe binaries, fixtures and a
copied Python environment are retained locally in the Git-ignored
`dev_archive/generated/ewald-axis-convention-20261108/` directory. The copied
environment still relies on the external system Python interpreter and native
OS libraries; its file manifest and hashes do not guarantee portability or
authenticate their origin. No trajectories or binaries are added to Git.

Next, specify and test a symmetric, converged reciprocal-vector enumeration on
held-out cells, while independently deriving the full-step pressure/impulse
reference—including rigid water and nonzero forces—before evaluating a new
barostat implementation.
