# Related POPC small-strain pressure follow-up

**The two-state follow-up failed its prespecified criteria.** The
[protocol](POPC_RELATED_PRESSURE_FOLLOWUP_PROTOCOL.md) compared three
pressure components for each of two related post-constraint cropped POPC
states, using ±1e-8 and ±5e-9 centroid strains. Both single-sided active-pair
cutoff audits passed. The [machine record](popc-related-pressure-followup.json)
retains the settings, energies, hashes, resource measurements and every
component result.

Three of six component comparisons failed:

- Seed 13079, Y: pressure difference 0.2953 bar against a 0.2186 bar limit;
  strain-convergence difference 0.2743 bar against 0.1093 bar.
- Seed 13079, Z: pressure difference passed, but strain convergence differed
  by 0.1372 bar against a 0.0973 bar limit.
- Seed 13093, Z: pressure difference passed, but strain convergence differed
  by 0.1989 bar against a 0.0927 bar limit.

The small energy differences make floating-point cancellation a plausible
contributor, but this comparison alone does not prove the cause. It does not
invalidate the earlier seed-13061 check or establish pressure correctness.

A separate [synthetic cutoff-jump test](ewald-lj-cutoff-correction.json)
reduced large-strain discontinuity errors, but its outside-cutoff case
retained a 0.00356 bar bias because it continued the wrong baseline branch.
The [baseline-aware follow-up](ewald-lj-baseline-correction.json) passed its
stricter synthetic inside/outside tests, with maximum corrected error below
5.6e-5 bar. These checks motivate a separately specified POPC follow-up;
they do not replace this failure or establish membrane or production validity.
