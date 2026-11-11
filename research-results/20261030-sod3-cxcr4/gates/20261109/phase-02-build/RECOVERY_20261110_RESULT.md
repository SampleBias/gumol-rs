# Phase 2 recovery and fresh water reference, 10 November 2026

Phase 2 remains open. This record separates locally recovered 9 November
artifacts from the newer developer's results, whose raw directories are not
present in this workspace. The commands below do not recover those missing
artifacts or establish a production environment.

## Historical artifacts

The local `dev_archive/generated/phase2-build` tree contains both historical
minimization manifests. Every file listed in each manifest's `output_sha256`
matches its recorded digest. The POPC manifest is
`5857ed744704b624888fee65b3d5e6d9a73917b0e02a5be9f0ac58def0cb2b3f`;
the WALP manifest is
`cb736f093c899027edfa9bccdd0487f6010cd06aa61858f79a90c3c02bfdecac`.
All recorded POPC preparation inputs match their current paths. Two WALP
preparation scripts have changed since that attempt; the original bytes remain
in its `sources` snapshots. The POPC and WALP conditional reference manifests
are present with all their listed inputs matching the current paths.

The prior six-case CPU and 96³ reference continuations, two heating attempts
and queued pressure comparison have no final attempt manifests. The original
water worker PIDs recorded by the supervisors were absent in a host process
check; their actual exit statuses were not recovered. Existing 1 fs native and
reference histories are partial; the 2 fs continuation histories are absent.
Some trailing native sample records are incomplete. POPC and WALP heating
histories end at steps 980 and 1050, respectively, short of the required 2000;
the queued pressure directory contains no comparison results. These partial
files do not establish a completed attempt or statistical acceptance. The
earlier rejected 64³ reference remains excluded. Preserve all partial data and
check for any additional evidence before drawing conclusions about its cause.

## Restored environment and new fixture

`dev_archive/generated/phase2-reference-env-20261110` is a new Python 3.14.8
environment with OpenMM 8.6.1, ParmEd 4.3.1 and NumPy 2.5.4. The existing
double-precision GROMACS 2024.5 installation passed the engineering environment
preflight. The prior developer used Python 3.12.15; this is not the same
installation. The host reports a GTX 1050 Ti and NVRTC 12.9 lists compute 61.
Tool availability alone does not validate GPU execution. Raw environment
manifests are retained under `dev_archive/generated/phase2-recovery-20261110`:

- CPU environment preflight SHA-256:
  `41b912653fb26514b6fe6a77248dff55e08c51909a991fcb9d0dc71425a05ef9`.
- GPU/NVRTC environment preflight SHA-256:
  `67665c25257098cf868374db3d625343089692a29943c26c351aa0a87d79dbf4`.
- New water fixture manifest SHA-256:
  `c2460dd4fc163af37e282394fd0e1b0ca832371042bd708741bbd6c5b49baf3c`.

The new 114-water fixture passed the existing preparation screens, with 342
rigid-water distances and maximum serialized relative error 1.3941e-7. Its
tangent-force component RMS was 6.8736 kJ/mol/nm. Its coordinate hash matches
the historical 9 November coordinate file; its own manifest and topology must
be used for new comparisons.

## Fresh bounded reference checks

The [prospective recovery protocol](recovery-water-reference-protocol-v1.json)
uses the existing water reference settings and tolerances with the new fixture
hash. The updated runner accepts an explicit protocol only when its implemented
settings, checks and limits match the original baseline. It snapshots both
protocols, the fixture and executable. A deliberately altered limit was rejected
before output creation.

Both 1 fs and 2 fs cases completed 1000 steps and passed all 342 constraint
checks at every step. Six native states per case passed independent OpenMM
Reference direct-Ewald force and energy-change comparisons. Across both cases,
no force components exceeded their limits; the largest component error was
0.001280 kJ/mol/nm and largest energy-change error was 0.000663 kJ/mol. The
initial energy difference is zero by construction. The final raw result is
`dev_archive/generated/phase2-recovery-20261110/water-reference-v2/manifest.json`,
SHA-256 `b5a358546a60458ee076573ff68ea232e3e38060e23f35dc1e133cbf04c56b12`.
The first run, made before adding the protocol-baseline guard, is retained
separately as `water-reference`; it also passed.

The separately specified [CPU PME preflight](recovery-water-pme-preflight-v1.json)
then compared the five saved states from each timestep against direct Ewald.
All ten native and 96³ CPU PME force and energy-change comparisons passed their
component-specific limits. The largest CPU PME component difference was
0.012027 kJ/mol/nm, within the applicable absolute-plus-relative limit; the
largest CPU PME energy-change error was 0.001074 kJ/mol. The first state of
each trajectory is its energy baseline. The raw manifest is
`dev_archive/generated/phase2-recovery-20261110/water-pme-preflight/manifest.json`,
SHA-256 `f157e79fd2e17e39d8c06285c5aea4dec0674706244cee7af3cbea93d9f3df22`.
This only covers the retained states; later trajectory states require their own
checks.

The [matched-momentum recovery pilot](recovery-internal-pilot-v1.json) ran the
existing internal-ensemble worker for one 1 fs, 1000-step case. It passed all
native constraint records, all 1000 reference momentum projections, and its
native and reference independent checkpoint comparisons. Maximum sampled COM
kinetic fractions were 3.31e-13 for native and 8.10e-33 for the reference; the
maximum sampled reference constraint error was 3.09e-8. The raw manifest is
`dev_archive/generated/phase2-recovery-20261110/internal-pilot/manifest.json`,
SHA-256 `6545bc4571c97aa7b9d758a862aea9e36f254a6d50a2873d3183779c3ad703a0`.
The first invocation was rejected before output creation because the prospective
protocol contained a truncated PME-preflight hash; the hash was corrected
before the pilot ran. Timings include overlap with GPU membrane heating.

## Longer continuation launched

The recovery controller passed its separate one-case pilot after its input and
source identity guards were added. The final pilot manifest is
`dev_archive/generated/phase2-recovery-20261110/controller-pilot-v3/manifest.json`,
SHA-256 `7c18ea9bd22263f93220f4d634d355f33622370f0fd235f571a8e7ba6190c7ee`.
Earlier controller pilots are retained separately. The controller rejects a
mismatched pilot hash before creating an output directory.

The [longer water protocol](recovery-long-ensemble-v1.json) starts six cases,
with 20 ps warmup and 200 ps analysis per engine, using the existing statistical
criteria and a newly prepared fixture. Its launch manifest is
`dev_archive/generated/phase2-recovery-20261110/long-ensemble/launch.json`,
SHA-256 `8322cd875c71e23f0db97f53bda984f158a27b3a2fb52ef4f040137f3111d89d`.
The first three 1 fs workers were producing constraint histories as of
15:52 UTC on 10 November; that observation is not a completed result. Per-case
events and the final manifest, if produced, determine their outcomes.

New bounded GPU heating attempts use the previously checked historical POPC
and WALP checkpoints and write to `popc-heating` and `walp-heating` under the
same recovery directory. Both were recording histories at 15:52 UTC. The
[recovery pressure protocol](recovery-membrane-pressure-protocol-v1.json) keeps
the existing numerical criteria and extends only the queue allowance. Its
`membrane-pressure` attempt is queued until both heating manifests pass and
all six recovery water cases complete successfully; an unresolved statistical
assessment alone does not block those saved-state pressure checks. The queue
snapshots its pressure sources and ingredients before waiting; the source-lock
file SHA-256 is
`dd9ab1848297ff794830fd2f175526ead3e8b2c08d349c23b296bef35c936ddb`.
The pressure calculation remains conditional on its prerequisites and has not
yet run. Recheck all live statuses and actual exits before interpreting them.

The new POPC heating attempt subsequently completed with exit code zero and
`passed_bounded_heating_checks`. All 2000 steps and 25,856 monitored distances
passed the constraint screen (maximum relative error 1.00e-10). Required GPU
pair and Coulomb counters were each `[2001, 0, 0]`; the final 500-step mean
temperature was 299.55 K against the 303.15 ± 5 K screen, and the minimum
measured heavy-atom contact was 0.2422 nm against the 0.2 nm minimum. All seven
files listed in the output manifest matched their hashes. The raw manifest is
`dev_archive/generated/phase2-recovery-20261110/popc-heating/manifest.json`,
SHA-256 `126b7bda1206469bafa80db80ab5bdae62544f21eefb63441b168b60eb054259`.
This two-ps fixed-cell ramp and hold is not structural equilibration or a
validated pressure-coupled ensemble; it is not an exact restart.

The WALP23/POPC heating attempt also completed with exit code zero and
`passed_bounded_heating_checks`. All 2000 steps and 24,867 monitored distances
passed the constraint screen (maximum relative error 1.00e-10). GPU pair and
Coulomb counters were each `[2001, 0, 0]`; the final 500-step mean temperature
was 299.68 K against the 303.15 ± 5 K screen, and the minimum measured heavy-atom
contact was 0.2423 nm against the 0.2 nm minimum. All seven files listed in
the output manifest matched their hashes. The raw manifest is
`dev_archive/generated/phase2-recovery-20261110/walp-heating/manifest.json`,
SHA-256 `9be5226eb078af4b5b4d89ca8a8f4fe323e119074f70df93bd57e94150a8d6e2`.
The same limitations on equilibration, pressure coupling and restart apply.

The three longer 1 fs water cases subsequently completed, including native and
reference checkpoint comparisons, monitored constraints and momentum checks.
An interim application of the existing three-replica assessment gives
`unresolved`: the temperature difference interval is [-3.076, 1.469] K within
the ±5 K engineering margin, but at least one temperature stationarity screen
fails. Potential energy and volume meet their individual engineering screens.
At the time of this interim assessment, the 2 fs batch and full assessment
were pending; both later completed, with unresolved statistical screens at
each timestep. See the [11 November assessment](RECOVERY_20261111_ASSESSMENT.md).
The separately retained
`dev_archive/generated/phase2-recovery-20261110/interim-1fs-assessment.json`
records the input hashes, SHA-256
`c7825a28fe870d4e4f26978dfaf27144f87dca9487e6cad56385b19a68bc0bda`.
This interim result cannot establish ensemble acceptance or justify changing
the prespecified criteria.

These checks are short fixed-state engineering comparisons. They do not
establish ensemble equivalence, production pressure, membrane equilibration or
long-term timestep stability. Generated files and environments are ignored by
Git and require separate retention; hashes are not backups.
