# Prospective reciprocal-rule and precision-aware water reference

Both investigations are research-only. Build any Ewald change in an isolated
tree, keep Gumol defaults unchanged, do not run longer pressure trajectories,
and preserve all prior failed tests and tolerances.

## Reciprocal cutoff rule

Test a symmetric closed-cube/spherical-mask variant with explicit, finite
`0 < accuracy < 1`. Let the existing alpha estimate be `α₀`; choose
`α = max(α₀, sqrt(−ln accuracy)/r_c)`. Starting with the existing error
estimate evaluated using the longest orthorhombic cell length, require
`kmax ≥ ceil(α Lmax sqrt(−ln accuracy)/π) + 2`. Reject diagnostic values above
96 rather than silently truncating. This is a conservative **heuristic**:
the Gaussian envelope at the longest-axis index is small, but neither this
rule nor the nominal accuracy is a rigorous bound on every force or energy.
Keep the same reciprocal symmetry, real-space cutoff, exclusions and 1–4
handling. It is not a production implementation.

Use new orthorhombic cells `(32,49,104)`, `(35,38,75)` and `(40,51,64)` Å,
six neutral charges `(1,−1,.75,−.75,.25,−.25)` e, no LJ, bonds or
exclusions, two configurations including 9.9 Å and 10.1 Å pair separations,
six axis permutations and nominal accuracies 1e-5 and 1e-7. Compare the
candidate and the earlier symmetric variant on all 72 cases at 10 Å cutoff.
Use OpenMM CPU direct Ewald at 1e-10 as the primary independent reference and
a NumPy real/reciprocal sum at each candidate alpha with 64 and 80 reciprocal
indices in the original and one cyclically permuted orientation. Require
the two NumPy sums to agree within 1e-8 kJ/mol and 1e-7 kJ/mol/nm per force
component and meet the earlier OpenMM limits. Check every engine result against
OpenMM using `0.01+1e-5|E_ref|` kJ/mol and `0.01+1e-4|F_ref|` kJ/mol/nm.
Require candidate axis differences below 1e-8 kJ/mol and 1e-7 kJ/mol/nm. The
candidate passes only if every reference, accuracy and symmetry check passes.
Record its kmax, alpha, elapsed times and resource-sensitive limits; passing
these small cells does not validate arbitrary configurations, virials,
triclinic cells, electrostatic exceptions, large-system resources or pressure.

## Precision-aware rigid-water reference

Independently solve each recorded two-step water case from the prior full-step
experiment with a 70-digit Decimal Newton/KKT position projection and dense
velocity-constraint solve. Reconstruct the same binary64 initial state and
forces; use original binary64 constraint targets for comparison to the NumPy
mass-metric branch. In a separately labeled precision-matched comparison, use
the exact binary32-rounded targets observed in the previous OpenMM Reference
outputs, retaining the same original initial state, for comparison to OpenMM.
The targets differ by construction; this does not erase the original failure.

For both comparisons, inspect every step's saved coordinates, velocities,
all A/D/S/B per-particle impulses, moments and pressure at matching stages.
Use limits 1e-11 nm, 1e-8 nm/ps, 1e-7 Da nm/ps, 1e-5 kJ/mol per moment and
1e-5 bar per pressure component. Require 70- and 90-digit calculations to
agree within 1e-25 in the same numerical units, Newton residuals below 1e-50,
and all constraints and momentum identities to hold. If Decimal and OpenMM
projectors disagree despite matched effective targets, report the discrepancy;
do not replace or reinterpret the original prespecified water bond failure.
The pressure ledger is the proposed convention shared by the calculations,
not an independent validation of its physics or ensemble.

Retain exact scripts, binaries, fixture hashes, precision settings, failures
and references. Reviewer selection remains deferred.

Background: [OpenMM's Ewald documentation](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html)
explains that an Ewald error tolerance is an estimate, not a rigorous bound.
