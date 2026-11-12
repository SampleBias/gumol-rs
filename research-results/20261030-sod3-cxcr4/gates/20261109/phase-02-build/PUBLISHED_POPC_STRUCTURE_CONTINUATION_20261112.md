# Published POPC structure and matched short continuations

The [published Lipid21 POPC trajectory](https://zenodo.org/records/14776136)
contains saved states from 100 to 500 ns of one GROMACS simulation, after the
authors removed its first 100 ns. It is a physical reference trajectory, not
a Gumol trajectory. The original files were hash checked, and the
[analysis protocol](published-popc-structure-protocol-v1.json) was frozen
before this analysis.

## Reference structure

Sampling once per ns gives 401 frames including both endpoints. The table uses
the first 400 samples in eight nonoverlapping 50 ns blocks. The final endpoint
is saved but excluded from block summaries to keep blocks equal. Values are
descriptive means; the block standard error assumes independent block means,
which has not been established.

| Observable | Mean | 50 ns block SE | First 200 ns | Last 200 ns |
| --- | ---: | ---: | ---: | ---: |
| Area per lipid, nm² | 0.63111 | 0.00151 | 0.63371 | 0.62851 |
| Phosphorus leaflet separation, nm | 3.7132 | 0.0112 | 3.6934 | 3.7330 |
| PA C4–H signed order | -0.2036 | 0.0024 | -0.2018 | -0.2053 |
| PA C8–H signed order | -0.1966 | 0.0028 | -0.1944 | -0.1988 |
| PA C12–H signed order | -0.1360 | 0.0020 | -0.1372 | -0.1347 |
| OL C4–H signed order | -0.2010 | 0.0024 | -0.2050 | -0.1971 |
| OL C8–H signed order | -0.1188 | 0.0021 | -0.1172 | -0.1205 |
| OL C12–H signed order | -0.0945 | 0.0017 | -0.0919 | -0.0971 |

Area is box Lx × Ly / 64; thickness is the periodic separation between the
mean phosphorus planes, not total membrane/water box thickness. Leaflet
membership was fixed from the first sampled frame; no sampled phosphorus was
closer to the opposite leaflet's mean. Tail values use one named C–H bond at
each site and the signed convention `(3 cos² θ - 1)/2`; they are not full
NMR order profiles. The trajectory coordinate resolution is 0.001 nm.

The first and last 200 ns differ by about -0.0052 nm² in area and +0.0396 nm
in phosphorus separation. Block-to-block variation and possible serial
correlation preclude treating the block SE as a proven confidence interval or
declaring convergence from these data alone. Sampling every 1 ns also misses
faster fluctuations. The reference starts from one simulation with its own
thermostat and semi-isotropic barostat; its structure does not validate
Gumol's NPT ensemble, pressure, membrane equilibration, or WALP23.

The analysis manifest SHA-256 is
`365f53c18c7e1b1134709b2c44a42e5875f2ff82ccc21ac5fe0b09a824d71b1e`.
The selected coordinate series, block values, source snapshots, and full
manifest are retained in the ignored generated directory.

## Matched short continuations

The separately frozen [continuation protocol](published-popc-continuation-protocol-v1.json)
starts with one 100-step test; the remaining runs are conditional on its
prespecified screens. Native geometry is checked every step; GROMACS geometry
is checked every ten steps. Both use fixed-cell NVE with newly seeded and
constraint-projected velocities, and GROMACS uses the prior projected
half-kick startup alignment. They are new short trajectories, not exact
restarts: the published XTC does not contain velocities. The original
pre-alignment failures remain in the earlier
[short dynamics report](PUBLISHED_POPC_SHORT_DYNAMICS_20261112.md).

The initial 100-step native worker completed in 464.2 seconds, with all
25,856 constraints checked at every step and maximum relative error
`9.99999e-11`. Its GROMACS preprocessor stopped before integration because
`-maxwarn 0` rejected the expected warning about disabled center-of-mass
removal. The initial failure and its manifest
(`3e988040889cac9046f846c5db911701d76ad61b3a7558b9c98d7c5e6c6f4a`)
are retained. A separate [recovery record](published-popc-continuation-recovery-v1.json)
pins the completed native files and permits exactly that one named warning;
the retry checks the complete preprocessor warning list before dynamics. The
physical settings and numerical limits are unchanged.

The controlled retry compared steps 0, 10, 50 and 100 of the native and
original-topology GROMACS trajectories. It passed the original position,
velocity and force-component limits through step 50. At step 100, maximum
position difference was `6.31e-6 nm` (limit `1e-4 nm`), maximum velocity
difference was `0.0002864 nm/ps` (limit `0.01 nm/ps`), and 28 force components
exceeded the predeclared absolute-plus-relative limit, with maximum absolute
force difference `0.0351 kJ/mol/nm`. These forces are evaluated on the two
slightly different trajectory states; this failure alone does not establish a
same-state force error. GROMACS constraint error was at most `4.31e-7` over
11 saved frames (every 10 steps); native constraints were checked every step.
The native temperature was 303.15 K initially and 301.04 K at step 100.

The retry manifest SHA-256 is
`3ee85043feef3a6f6aa173b7fd292647b77dc3f307025c01972e160c46858654`.
The frozen stopping rule leaves the remaining 100- and 1,000-step cases
unrun after this numerical screen failed. Ten-step agreement on related frames
and 100-step numerical proximity do not prove membrane equilibration,
pressure-coupled behavior, or stability over longer periods.

## Same-state diagnostic

After observing the step-100 failure, a separately specified
[diagnostic](published-popc-continuation-force-diagnostic-v1.json) evaluated
the original GROMACS topology on the saved native step-100 coordinates. All
97,536 force components passed the earlier absolute-plus-relative force
limit; maximum absolute difference was `0.01095 kJ/mol/nm`. The two
reference meshes also passed their earlier convergence limits. In a separate
comparison of GROMACS forces on the native and GROMACS trajectory states,
27 components exceeded the same force limit, maximum `0.03464 kJ/mol/nm`.
This is consistent with the sensitivity of forces to small differences in
the positions, although it does not prove every source of divergence. The
strict trajectory-screen failure is not changed to a pass. The diagnostic is
post-observation, involves one related frame and one timepoint, and cannot
establish long-run stability or equilibrium.

The diagnostic manifest SHA-256 is
`fe7ca1b9f1189b7cee6556c2420b51c0fe713ee698735f06b4ec0750d5108cb5`.
All 74 output hashes across the structure, recovered continuation and
diagnostic manifests matched. This work used local CPU compute only.
