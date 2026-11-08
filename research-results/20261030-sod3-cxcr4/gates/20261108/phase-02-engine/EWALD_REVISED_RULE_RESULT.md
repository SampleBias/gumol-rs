# Ewald split and revised diagnostic rule

**Decision: the revised rule is promising for the tested static states, but
remains a research candidate.** It passed the prespecified comparisons on
three related POPC perturbations and 16 synthetic charge configurations. It
is not an established general error bound or a production solver change.
Gumol's production defaults and engine code remain unchanged.

## Separating the error

On the previously used 8,273-atom POPC state, the
[four-way split experiment](popc-ewald-split.json) varied alpha and the
reciprocal cutoff independently. At the original default alpha
`0.339307 Å⁻¹`, increasing `kmax` from 32 to 48 changed force components by
at most `3.25e-4 kJ/mol/nm`, while 44 components still failed against the
converged OpenMM Reference result. At the stronger alpha `0.401473 Å⁻¹`,
increasing `kmax` from 32 to 48 changed force components by up to `2.52e-2`;
32 left 37 failures, whereas 48 passed the same component limits. Thus alpha
and reciprocal cutoff must be considered together for this state.

The subsequent independent [real-space shell audit](popc-real-shell-audit.json)
summed 5,105,142 ordinary charged pairs from 10 Å to 15.509 Å, with Amber
electrostatic exceptions excluded. Its predicted low-minus-high alpha force
difference matched the measured high-minus-low alpha difference at kmax 48
to a maximum residual of `5.31e-8 kJ/mol/nm`. This strongly supports the
omitted screened real-space shell as the main source of the alpha-dependent
error **for this state**. The audit uses a finite minimum-image shell; it is
not a bound on farther images, other systems or all remaining error. The
[protocol](EWALD_SPLIT_DIAGNOSTIC_PROTOCOL.md) and
[follow-up protocol](EWALD_REAL_SHELL_AUDIT_PROTOCOL.md) preserve the setup.

## Revised rule and static checks

The isolated [candidate patch](ewald-revised-rule-experimental.patch) applies
the prior symmetric rule with an internal selection tolerance of
`0.01 × requested accuracy`. At requested 1e-5 this reproduces the prior
candidate's 1e-7 parameter choice, which is verified in the
[boundary and mapping check](ewald-revised-bounds.json). This deliberate
margin is a heuristic, not a mathematical promise that every force satisfies
a nominal tolerance; [OpenMM likewise documents](https://docs.openmm.org/latest/api-c%2B%2B/generated/NonbondedForce.html)
its Ewald tolerance as an estimate rather than a rigorous per-atom guarantee.
The diagnostic still panics on invalid inputs or excessive reciprocal index;
it is not production error handling.

The [prospective related-state protocol](EWALD_REVISED_RULE_HELDOUT_PROTOCOL.md)
used three previously generated static POPC perturbations. Each rigidly
translated residues by at most 0.01 Å from the original fixture, so the
configurations are new but closely related, not independent membrane
preparations. Against OpenMM Reference 1e-10, all revised comparisons passed;
the old candidate failed 29, 30 and 35 force components. The largest revised
component error was `9.95e-4 kJ/mol/nm`. OpenMM Reference 1e-9 versus 1e-10
passed the same convergence checks on all three states. The
[full results](ewald-revised-heldout.json) pin the inputs and all outputs.
The revised runs took 18.1–21.4 seconds and the old runs 8.4–8.6 seconds on
this machine for these fixed states; concurrent build/test activity means
these are diagnostic timings, not a controlled benchmark.

The additional [synthetic protocol](EWALD_REVISED_SYNTHETIC_PROTOCOL.md)
tested two new box shapes, two new neutral six-charge patterns, two reused
coordinate templates and two axis orientations. All 16 revised cases passed
against OpenMM Reference and independent 64/80-index NumPy sums; all eight
axis checks passed. The old candidate also passed these 16 small systems.
The largest revised force-component error against OpenMM was
`2.51e-4 kJ/mol/nm`; the largest 64→80 force difference was `1.14e-12`.
See the [full synthetic result](ewald-revised-synthetic.json).

These checks share Amber inputs with the reference and do not establish
independent force-field import, broader configurations, charged systems,
triclinic cells, PME, GPU execution, virials, physical membrane sampling, or
safe study-scale resource requirements. A 96-index cap alone does not bound
total memory or run time. No longer interacting pressure trajectories were
run.

## Regression investigation

Unchanged tests on the isolated revised candidate still produced **39 passes
and three failures**. The two parameter-selection tests assert values from
the earlier policy. An independent [water golden audit](ewald-water-golden-audit.json)
reproduced both the original and candidate finite sums to within `7e-18`
internal energy units: the changed finite sum includes three additional
reciprocal vectors. This explains the exact-energy mismatch; it does not by
itself prove either finite sum converged.

In a separate temporary tree only, the
[test-only patch](ewald-regression-test-only.patch) checks the revised
parameter constraints and the independently calculated closed-vector water
energy. The adapted Ewald subset passed 42/42. The original three failures
are preserved and have **not** been reclassified as unchanged-test passes.
The [regression record](ewald-revised-regressions.json) pins both logs and
both source trees. Root Ewald tests also passed 42/42; the earlier research
unit tests passed 4/4. `cargo fmt --check`, Python compilation and
`git diff --check` passed; rustfmt warned about unsupported repository options.

Exact diagnostic sources, binaries, generated inputs, output force arrays and
logs are stored under the git-ignored
`dev_archive/generated/ewald-revised-rule-20261108/`. The reports retain
their original `/tmp` paths and SHA-256 pins; relocate or regenerate files to
rerun. Reference execution depends on the retained OpenMM/NumPy environment
and its native interpreter and libraries described in the
[previous result](RECIPROCAL_RULE_WATER_PRECISION_RESULT.md).

The next investigation should test the rule on independently prepared and
more diverse membrane and charged configurations, validate energy, forces
and virial against an independently configured reference, and measure
explicit time and memory limits before considering production integration.
Constraint-pressure timing, membrane benchmarks, actual study systems and
independent validation of the completed application remain open. Reviewer
selection remains deferred.
