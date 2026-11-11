# Recovery ensemble and pressure-queue assessment, 11 November 2026

Phase 2 remains open. The previously running six-case water investigation
completed: each of three independent replicas at each of 1 and 2 fs ran
20 ps warmup and 200 ps analysis for both the native and independent reference
systems. Every worker exited zero without timing out; all native completed-step
constraint histories and native/reference fixed-state checks passed. All 42
files listed in the six case output manifests match their recorded hashes.
The full raw manifest is
dev_archive/generated/phase2-recovery-20261110/long-ensemble/manifest.json,
SHA-256 12efdaa07d3e5690643a5493355250f03175ffcb0919dc39a1443f0bd14b5e8c.

The existing prespecified statistical assessment remains unresolved at both
timesteps. At 1 fs, temperature is within the difference margin and meets
effective-sample-size requirements, but a stationarity screen fails. At 2 fs,
volume is within the difference margin and meets effective-sample-size
requirements, but a stationarity screen fails. Other individual observable
screens pass. Neither result proves ensemble equivalence or justifies changing
the original criteria.

The two 2 ps POPC and WALP23/POPC fixed-cell heating attempts previously
reported in [the recovery record](RECOVERY_20261110_RESULT.md) completed their
engineering screens; all seven listed output hashes match for each. They are
not equilibrated, validated NPT configurations.

The queued full-membrane pressure attempt reached its gate after those results
but failed before any pressure comparisons. Its manifest reports an existing
queue.json file: the runner tried to create that same path twice, while the
shared JSON writer intentionally refuses to overwrite files. The original
failure remains in
dev_archive/generated/phase2-recovery-20261110/membrane-pressure/manifest.json.
The runner now writes separate queued and running records, preserving both,
and its queue-transition regression test passes.

On 11 November, a separate pressure follow-up was completed in
dev_archive/generated/phase2-recovery-20261110/membrane-pressure-followup-20261111.
It uses the existing recovery protocol, input states, reference grids and
limits; the completed but statistically unresolved water investigation
satisfied that protocol's worker-completion prerequisite. The queue advanced
and all four states completed, but the result was unresolved. Every force,
geometry and reference-mesh screen passed. All twelve pressure components
failed: native pressures were approximately 170.70 bar lower for POPC and
153.04 bar lower for WALP, far outside the individual 0.10–0.47 bar limits.
The manifest SHA-256 is
798158d03d42568ab6f625f01cfa8a7141d54ec81183c27ebfb199079eff5e3f.
This result does not establish thermodynamic pressure, ensemble acceptance or
membrane equilibration.

## Dispersion-convention investigation

A separate diagnostic compared the same minimized POPC and WALP states with
the native dispersion correction enabled and disabled, and independently
measured OpenMM's dispersion energy correction. The native pressure uses the
integrated force-tail virial; differentiating the reference's dispersion tail
energy gives a different pressure for a fixed cutoff. The explicit analytic
tail-virial sum matched the measured native toggle for both systems. The
predicted convention differences explain the original minimized-state offsets
to within 0.019 bar. The audit manifest SHA-256 is
fb73cd32589e65ee5fa1bb6bc97d10dbf59c15640124172d499bc1065a4253ba.
The first audit attempt rejected tiny numerical differences between repeated
native states because it required byte-identical coordinates; its failed
manifest is retained with SHA-256
ae6e57c9f1ad66dcca53dc8c3f34f0b9680cfc5700fae9b59c7dfd5aab3d836c.
The follow-up applied explicit tight state-comparison limits.

A post-hoc analysis applied the convention difference to the four existing
states. All twelve residuals were within the original component limits; the
largest was 0.0181 bar. The post-hoc manifest SHA-256 is
177fd518da72ad635e6d10fa3720e7170b7a53ec6f17ca2d2c8eddebde32082f.
This reuses the original data and does not reverse its failed assessment.
The old pressure manifest's 173 recorded input hashes still match except for
the intentionally rebuilt native diagnostic binary and its updated source;
their original bytes remain in that attempt's source snapshots.

A new prospective check used the earlier 1000-step POPC and WALP heating
frames, the original pressure limits, and an explicitly documented analytic
convention adjustment under the
[related-state protocol](pressure-dispersion-related-state-protocol-v1.json).
Both states passed all six pressure components, force, reference-mesh and
geometry screens; the maximum pressure difference was 0.01691 bar. All 179
recorded inputs match their hashes. The raw manifest SHA-256 is
d06cfbcdb5f34d237cb3cc04c77860f46bcbb7baa76fc60a857d042ecd701aff.
These frames are related to the original heating trajectories and therefore
do not establish independent ensemble, equilibration or production validity.
