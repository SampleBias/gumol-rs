# Phase 2: out-of-cutoff Ewald exception failure

**Historical status: failed before repair, 07 Nov 2026.** The later
[repair record](EWALD_EXCEPTION_REPAIR_RESULT.md) describes the targeted
synthetic checks and remaining limits. The predeclared
[stress case](AMBER_EWALD_OUTSIDE_PROTOCOL.md) did not reach the GROMACS
force comparison. Its pinned 2024.5 double-precision `grompp` rejected frame 0
because the excluded 1–5 pair was 1.184 nm apart, beyond the 1 nm cutoff.
The [full diagnostic](amber-ewald-outside-grompp.log) was retained. The
GROMACS engine therefore cannot serve as a valid numerical reference for this
case under these settings. No GROMACS force or energy pass is claimed.

Gumol's release build nevertheless returned finite forces for that frame.
Inspection of `real_space_energy_pair` and `real_space_force_pair` shows that
they return zero beyond the cutoff; an assertion is debug-only. The
neighbor-list path also considers only cutoff neighbors. A later, explicitly
post-hoc [analytic difference diagnostic](amber-ewald-outside-diagnostic.json)
compared the same fixed coordinates with the explicit 1–5 exclusion present
and removed. Gumol returned **exactly zero** energy and force changes. The
unexcluded bare local pair has approximately `14.0781 kJ/mol` energy and
force on atom 0 `[-11.5435, -2.8106, -0.4015] kJ/mol/nm`. With the chosen
Ewald damping, the omitted long-range correction is close to this bare-pair
difference. This comparison is an analytic pair-difference diagnosis, not a
complete independent periodic reference or proof that a correction is fixed.

The same real-space routines are used by PME, but this observation does not
measure a PME case. The in-cutoff passing fixtures do not cover this boundary.
Before using these paths for affected systems, either correctly handle or
reliably reject out-of-cutoff exceptions throughout execution, including
neighbor lists, virial and energy-difference paths, and independently test
the chosen behavior. GROMACS explicitly rejects this geometry here; using it
as though it supplied a force reference would hide the failure.

The generated frame-0 inputs had SHA-256 hashes: topology
`a132e5d17d6a2a2da60adaab8396b84f6558e8dad23947c656c5dd7a7faee4d5`, Amber
topology `f5a45d43cd4f85dadabd28c18ab199696921ed01353c16eb6c4782c5f4333ece`,
coordinates `ee5b33f958061715c99ecceaa494e4f33df47aa8cc4a7afaa174227d3a80e0e1`,
and MDP `b3be8475552074717b01bb5937f65417246fd7c283a96049fc9ef2b5dfff950e`.
The fixture, generators, source and executable hashes are in the diagnostic
record. Temporary files and their paths are not durable evidence by themselves.
