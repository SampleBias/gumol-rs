# Local water fixture and independent checkpoints

Phase 2 remains open. The pinned reference Python packages were installed in
the ignored local environment `dev_archive/generated/phase2-local-reference-env`
using Python 3.12.15, OpenMM 8.6.1, ParmEd 4.3.1 and NumPy 2.5.4. This is a
separate installation from the environment on the other machine. GROMACS and
full-system GPU performance were not established by this work.

Using `scripts/phase2.py prepare-water` and the existing engineering profile,
a fresh 114-water, 342-atom fixture was minimized and exported. All 342 rigid
water distances, including 114 added H–H constraints, were audited. The
serialized maximum relative error was 1.3941e-7 and projected tangent-force
component RMS was 6.8736 kJ/mol/nm, within the profile's screens. The local
fixture manifest is retained at
`dev_archive/generated/phase2-local-build/rigid-tip3p-1/manifest.json`,
SHA-256 `a0aa1fec0cae0f07e681ef3b21169e23cb893c27ab2a8d08cfa9ced04f30e04b`.
Its coordinate and PDB hashes match the earlier recorded preparation, but its
topology hash differs. It is a new fixture; the historical frozen comparisons
must not be reused by assuming the topology bytes are identical. The prepare
manifest records the tracked diff hash, but did not retain those exact diff
bytes; its fixture files and manifest are the retained preparation artifacts.

Under the [prospective local protocol](local-water-reference-protocol-v1.json),
two CPU runs of 1,000 steps used 1 and 2 fs, respectively. Each checked all
342 distances at every completed step. Maximum relative errors were
9.99992e-11 and 1.69109e-13. For each case, the initial state and five fixed
checkpoints were compared with the independently constructed OpenMM Reference
direct-Ewald model. All 12 force comparisons and all energy-change checks met
the frozen limits. The largest absolute component-force errors were 0.001280
and 0.001201 kJ/mol/nm; the largest energy-change errors from each initial
state were 0.000593 and 0.000663 kJ/mol. The initial energy-change comparison
is zero by definition. These are one seed per timestep and do not establish
pressure-coupled trajectory agreement or ensemble validity.

The raw results, input/source/executable snapshots and tracked patch are in
`dev_archive/generated/phase2-local-water-reference-20261109-1`.
Its manifest SHA-256 is
`a1c0c44a03abf254eac4def4299288fbc135477e0e88353645fda25c183236bc`.
The manifest also records the exact commands and reference XML hash. These
generated directories and the local Python environment are ignored by Git and
need separate retention.

Separately, ten already captured checkpoints from the earlier momentum
observation passed the same independent force and energy-change limits under
the [checkpoint protocol](momentum-independent-checkpoint-protocol-v1.json).
The maximum component-force error was 0.001222 kJ/mol/nm and maximum
energy-change error was 0.000234 kJ/mol. That analysis was planned after the
trajectories were collected and used each case's first checkpoint as the energy
baseline. Its raw manifest is retained at
`dev_archive/generated/phase2-momentum-reference-20261109-1/manifest.json`,
SHA-256 `cae0486231bad129aba4717ae044bc9f57d13b5e5b9a3a99f88ffc229e7ad4c0`.
It does not resolve the original failed byte control or the momentum and
thermostat convention mismatch.

The fresh fixture also completed the separate, unshifted-LJ
[semi-isotropic molecular trial protocol](local-water-molecular-trials-protocol-v1.json).
At each timestep, all 1,000 completed-step constraint records passed and all
40 saved proposals agreed with independently reconstructed OpenMM forces,
trial energy changes, dimensionless costs and decisions. Each case had 38
accepted and two rejected proposals, with 19 lateral and 21 normal moves.
Across both cases, the largest component-force error was 0.000997 kJ/mol/nm,
the largest trial energy-change error was 0.0000267 kJ/mol and the largest
dimensionless cost error was 0.0000106. Maximum completed-step relative
constraint errors were 9.99997e-11 and 1.08564e-13 at 1 and 2 fs. This is
conditional trial arithmetic on one seed per timestep, not ensemble or
membrane acceptance; the separate shifted-LJ checks above use a different
energy convention.

The trial run's raw captures, independent checks, source/executable snapshots
and tracked patch are in `dev_archive/generated/phase2-local-molecular-trials-20261109-1`;
its manifest SHA-256 is
`1767655ed2170394565fe2ab16d3d24f2387b1c4d219f27a88f20c33869e6547`.

A separate [required-device protocol](local-water-gpu-trials-protocol-v1.json)
ran the same two bounded trial cases outside the sandbox on a GTX 1650,
compute capability 7.5, driver 615.78.08 and NVRTC 13.4. Both cases passed
the independent trial and geometry checks. Each recorded 1,079 successful
pair evaluations and 1,079 successful Coulomb evaluations, with zero fallback
and zero device errors; the 342-atom GPU threshold was a diagnostic override.
The largest absolute force-component error was 0.000997 kJ/mol/nm, and the
largest trial energy-change error was 0.0000267 kJ/mol. This short water check
does not establish membrane performance, long-time GPU accuracy or a production
configuration. Its ignored raw directory is
`dev_archive/generated/phase2-local-gpu-trials-20261109-1` and its manifest
SHA-256 is `76d51c370a55dfadfe172214722c735c0fbe4c8dfe5f98956ed37d99dd6892ba`.
