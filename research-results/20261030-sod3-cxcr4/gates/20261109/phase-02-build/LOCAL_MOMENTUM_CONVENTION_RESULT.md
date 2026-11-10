# Local momentum-convention investigations

Phase 2 ensemble qualification remains open. The diagnostic example now offers
an explicit `--internal-dof-momentum` option for the fixed 342-atom water
case. It configures 345 removed degrees: 342 distance constraints plus three
global translation degrees. The CSVR thermostat and reported temperature then
use 681 degrees. It records total momentum, center-of-mass kinetic energy and
internal temperature; it does not remove translation at each native step or
change the default 684-degree route.

Under the [first prospective protocol](local-momentum-convention-protocol-v1.json),
one 1,000-step case at each of 1 and 2 fs was run on the fresh local fixture.
All native completed-step constraint histories passed, as did independent
OpenMM fixed-state force and energy-change comparisons at five checkpoints per
case. The largest component-force error was 0.001230 kJ/mol/nm, and the
largest energy-change error was 0.000257 kJ/mol. The largest sampled native
center-of-mass kinetic energies were 2.68e-10 and 4.96e-10 kJ/mol.

An independently reconstructed OpenMM Reference run used LangevinMiddle,
isotropic Monte Carlo pressure and `CMMotionRemover(1)`, with initial global
translation removed and internal temperature calculated using 681 degrees.
At the recorded sample point, its largest center-of-mass kinetic energies
were 0.203 and 0.515 kJ/mol at 1 and 2 fs. Sampled reference constraint errors
were at most 3.085e-8. Therefore the native and remover-only reference samples
did not exhibit the same zero-momentum convention. This observation does not
by itself identify the implementation detail responsible or establish an
ensemble discrepancy.

A separately [predeclared follow-up](local-momentum-projection-followup-v1.json)
retained the native data and repeated the reference cases with an additional
mass-weighted translation removal after every completed reference step. The
maximum sampled post-projection center-of-mass energies were 4.28e-30 and
4.78e-30 kJ/mol; the maximum immediately before the extra per-step projection
was 0.539 and 1.021 kJ/mol, respectively. All 1,000 projections per case were
recorded, and sampled reference constraint errors stayed below 3.085e-8. The
explicit reference projection aligns the sampled convention much more closely
with the nearly zero native momentum in these cases. It changes reference
momentum handling, while native dynamics relies on near-conservation; it does
not establish that the stochastic algorithms or their stationary ensembles
are equivalent.

These are 1–2 ps, single-seed observations. Initial reference velocities are
random draws, whereas native velocities are rescaled after constraint setup;
their initial temperatures differ. Longer warmup, replicated sampling,
stationarity, effective sample size, matched observable definitions and
independent numerical checks remain necessary. The engine's experimental
pressure route still rejects MD controls, and this investigation does not
change or bypass that guard in native dynamics.

The ignored raw directories are
`dev_archive/generated/phase2-momentum-convention-20261109-1` and
`dev_archive/generated/phase2-momentum-projection-20261109-1`. Their manifest
SHA-256 values are
`2460eb0ae81740a87ba425d20e869a330d3c33287ca19aa27f3044df458f7fc1` and
`4c174f54d6ced79abced35f5bfdbc536dd0b45f30183cad7d61b2962dc83d191`.
They contain the native and reference observations and source snapshots; the
native run also retains its tracked patch. The helper was extended for the
projection follow-up after the first run, so each manifest pins its own
source snapshot. These generated files require separate retention.
