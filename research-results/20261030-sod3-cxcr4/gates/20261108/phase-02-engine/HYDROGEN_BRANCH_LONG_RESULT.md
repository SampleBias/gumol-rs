# Longer hydrogen-branch comparison

**The targeted shared-sequence comparisons passed in all eight cases.** The
[prospective protocol](HYDROGEN_BRANCH_LONG_PROTOCOL.md) specified a
tetrahedral, three-bond branch with a heavy center and three light terminals,
two orthorhombic cells, fixed and semi-isotropically scaled cells, and 1 and
2 fs timesteps. Each case completed 2,000 steps: 2 ps at 1 fs and 4 ps at
2 fs. The dense KKT projection was compared with OpenMM Reference at every
step; both sides used the same experimental full-step pressure formula and
constant synthetic forces.

The largest differences over all cases and steps were:

| Quantity | Maximum | Limit |
| --- | ---: | ---: |
| Position | 9.66e-7 nm | 1e-6 nm |
| Velocity | 1.07e-5 nm/ps | 1e-4 nm/ps |
| Cell length | 2.35e-11 nm | 1e-6 nm |
| Stage impulse | 2.53e-7 Da nm/ps | 1e-5 Da nm/ps |
| Pressure | 1.14e-5 bar | 0.005 bar |
| Bond error | 1.09e-13 nm | 1e-9 nm |
| Radial velocity residual | 1.29e-14 nm²/ps | 1e-9 nm²/ps |
| Net internal impulse | 2.80e-11 Da nm/ps | 1e-9 Da nm/ps |

The position maximum was close to its bound; this should not be extrapolated
to longer trajectories. Cell lengths changed by 0.0101–0.0332 nm in the four
scaled cases and remained fixed in the other four. The omitted-postscale
projection control produced maximum bond errors of 1.38e-7–2.77e-7 nm in
the scaled cases, exceeding its 1e-10 nm sensitivity threshold. The
[machine record](hydrogen-branch-long.json) includes all maxima, checkpoints,
limits, source hashes and reference environment versions.

The shared pressure formula was not independently validated. Neither side
was an actual Gumol trajectory, and this synthetic constant-force system had
no thermostat, full force field, real membrane or production ensemble. The
test does not resolve the earlier [failed light-center comparison](COUPLED_CONSTRAINT_PRESSURE_RESULT.md)
or the legacy barostat mismatch. Matching corrections from different
projection algorithms within these limits does not establish that they are
mathematically identical. The implementation tests include tetrahedral fixture
geometry and explicit failure handling; no scientific defaults were changed.
