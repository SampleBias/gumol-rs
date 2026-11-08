# Bounded larger variable-cell Amber smoke capture

Add an explicit, separately versioned opt-in for engineering smoke captures
larger than the existing 128-atom diagnostic limit. It must preserve existing
record and capture versions, fixed scientific settings and default bounds.
The new profile is limited to 40,000 atoms, four steps, and 80,000
particle-steps. All limits are inclusive and must be checked before stepping;
the CLI must reject an over-budget input before launching normal validation.
It remains CPU/classical-Ewald only, and the existing diagnostic pressure
settings are not a scientifically parameterized POPC protocol. Limits bound
work units, not wall time or memory, and direct Ewald may still be expensive.

Use isolated run-record schema 4 and capture payload version 6 to identify the
larger profile, with exact fixed limits and algorithm settings in the profile.
Retain the existing per-frame cell trace and TRR segment verification, seeded
initialization and failure publication semantics. Provide a separately named,
versioned verified cell export for this profile so existing fixed-cell and
variable-cell consumers retain their original contracts. It must require the
same externally supplied source and offline-analysis record pins and verify
the trajectory and cell trace before export. All digests are integrity checks,
not authenticated provenance, scientific validation or restart guarantees.

Exercise a system larger than 128 atoms, verify an actual changing-cell TRR,
capture, offline analysis and new cell export, and reject altered source,
capture, trajectory or cell data, incompatible profiles and budget excesses.
Also rerun the existing version-3 variable and fixed-cell regression tests.
No synthetic system or successful smoke capture counts as a POPC or production
benchmark. A real membrane test requires a compatible, independently checked
Amber input and a resource estimate; the separate full POPC benchmark and
production gates remain open. Reviewer selection remains deferred.
