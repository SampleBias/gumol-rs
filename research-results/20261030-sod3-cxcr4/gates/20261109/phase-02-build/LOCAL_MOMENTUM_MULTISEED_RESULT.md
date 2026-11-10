# Local multi-seed momentum preflight

The [prospective preflight](local-momentum-multiseed-protocol-v1.json) completed
all six CPU cases: three fixed seed triplets at each of 1 and 2 fs, with 1,000
steps per case on the fresh local water fixture. The native diagnostic used
681 kinetic degrees and no per-step momentum removal. The independent OpenMM
Reference runs used LangevinMiddle and an explicit mass-weighted COM-velocity
projection after each step, in addition to `CMMotionRemover(1)`.

All 6,000 completed native steps passed their 342-distance constraint
histories. The maximum relative error was 9.99997e-11. All 30 saved native
force checkpoints passed the independent direct-Ewald component-force and
energy-change limits: zero force components exceeded their limits, the largest
absolute component error was 0.001316 kJ/mol/nm, and the largest energy-change
error was 0.000268 kJ/mol. Each case used its first saved checkpoint as the
energy-change baseline, so the first energy-change comparison is zero by
construction.

All 6,000 reference projections completed, with 21 finite momentum samples per
case and a maximum sampled reference constraint error of 3.085e-8. The largest
sampled native COM kinetic energy across the cases was 1.262e-9 kJ/mol; the
largest sampled reference COM energy after projection was 6.101e-30 kJ/mol.
This supports a practical comparison setup for further investigation; native
momentum is only approximately conserved while reference momentum is explicitly
projected, and their thermostat algorithms differ.

These runs last only 1–2 ps, include no equilibration or statistical
equivalence assessment, and do not qualify an ensemble, pressure estimator,
membrane, production setting or GPU. Seed triplets were fixed before the run;
all outcomes are retained, with no replacement or selective pooling. The
original 684-degree continuation and its missing artifacts remain separate.

The ignored raw directory is
`dev_archive/generated/phase2-momentum-multiseed-20261109-1`, including each
case result, histories, momentum samples, reference checks, executable and
source snapshots, and the tracked patch. Its manifest SHA-256 is
`ac75f9b3338e28c65b21f61c69177b6e7ec4a2dab4ff1e2d5aa34302a3409f20`.
The generated directory requires separate retention.

The separately specified [CPU 96³ mesh preflight](local-momentum-cpu96-preflight-v1.json)
then compared the CPU PME reference and native forces with direct Ewald on all
30 retained states. All component and energy-change checks passed. The largest
CPU-reference component difference was 0.009910 kJ/mol/nm and the largest
energy-change error was 0.002325 kJ/mol. This is a finite set of previously
generated states; later sampled states need their own checks. The ignored
preflight manifest SHA-256 is
`d6f4b49da9697462a629fe9f8fd1f9975821ac005079d8fb318369e62fc9f51d`.

The [CPU-reference pilot](local-momentum-cpu96-pilot-v1.json) completed 1,000
steps and 1,000 post-step momentum projections with the first seed at 1 fs.
All 21 reference samples were finite, the maximum sampled constraint error was
3.085e-8, and the maximum sampled post-projection COM kinetic energy was
6.437e-30 kJ/mol. It took 17.70 seconds while membrane preparations overlapped;
this is not a standalone capacity benchmark. Its ignored manifest SHA-256 is
`2b37306624977f227600f6d51bbfb1d4a65fa2fe077eb31f3f2a1d3ea78f76b1`.
Neither preflight closes a sampling or ensemble gate.

A separate [reference-checkpoint pipeline pilot](local-ensemble-reference-checkpoint-pilot-v1.json)
captured five new CPU-PME reference states and passed their direct-Ewald
component-force and energy-change checks. Its ignored manifest SHA-256 is
`e7752b3f5dcf1440276d88ee9c33a961209c8fd638972088043390c01f7a6531`.
The end-to-end native/reference worker and process controller also passed a
bounded one-case pilot. After adding guards for the closed membrane attempts,
the exact guarded source passed the separate
[third pipeline pilot](local-internal-ensemble-pipeline-pilot-v3.json); its
ignored manifest SHA-256 is
`9e46ecf794a4d1de2945e696cf58a9d48ed222b7d30769d174d6ec2d6194d2f3`.
The earlier pilots remain retained. These checks establish neither adequate
sampling nor a replica interval.

The longer six-case local investigation was launched at approximately 20:10
EST on 9 Nov 2026. A separately started CLI test suite was still running for
about its first minute, in addition to the explicitly permitted POPC
continuation. This was an unintended departure from the five-thread resource
plan; the CLI suite was interrupted and its results are incomplete. Preserve
this overlap in the run interpretation. Wall times from the investigation are
not standalone throughput measurements, and timeouts or incomplete cases must
not be treated as completed assessments.

As a partial observation, all three 1 fs native trajectories completed their
25,000 steps and their 342-distance constraint histories passed the existing
per-step check, with maximum relative error below 1e-10. The independent
reference calculations and the 2 fs cases had not completed at that point.
The three 1 fs cases subsequently completed: all native and reference saved
states passed their independent fixed-state numerical checks, and each case
met the sampled COM-fraction and geometry checks. All three 2 fs cases also
completed their native constraint histories, sampled COM-fraction checks and
independent native and reference saved-state numerical checks.

The final six-case assessment is **unresolved at both timesteps**. The 1 fs
temperature-difference interval was [-8.22, 4.00] K and the 2 fs interval was
[-7.96, 4.15] K; neither fits entirely inside the predeclared ±5 K margin.
Volume's effective sample size failed its minimum for both timesteps; at 2 fs
its difference interval also exceeded the predeclared margin. Potential-energy
intervals were within their engineering margins and the recorded stationarity
screens passed, but these observations do not override the unresolved
temperature and volume screens. The different native and reference thermostat
and COM handling also remain qualifications on interpretation. No trajectories
were selectively rerun or pooled with historical runs.

The ignored directory `dev_archive/generated/phase2-internal-ensemble-20261109-1`
contains all six results and raw histories, source snapshots and the original
launch record. Its final manifest SHA-256 is
`14e405e2f930109192fc206a3136645903178c3a95307be7dff41427ef0f9b4b`.
Retain that directory separately from the repository reports.
