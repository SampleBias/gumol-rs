# POPC patch capture: completed integrity checks, physical issues open

A two-step controlled capture completed for a minimized, cropped POPC/water
fixture, and its record, trajectory, offline analysis and cell export verified
against their supplied local SHA-256 pins. **The recorded dynamics are not
physically validated and should not be used as membrane results.** The last
cell scaling visibly distorts constrained bond lengths. The full membrane
benchmark and Phase 2 remain open; reviewer selection remains deferred.

## Preparation and input checks

The pinned 128-lipid source was converted using ParmEd 4.3.1 and OpenMM 8.6.1;
45,568 explicit source 1–4 pairs were restored and checked by the converter.
The fixed selection retained 34 lipids, 1,239 waters and 8,273 atoms, with
19 and 15 lipids in the two source-z-median groups. The selected, whole
molecules occupy a 31.018 × 31.17145 × 79.4475 Å orthorhombic box.

Cropping created artificial periodic seams and an initial 0.326 Å minimum
intermolecular heavy-atom separation. A fixed-cell OpenMM minimization reduced
that clash; the post-minimization minimum was 2.532 Å and the maximum atomic
force was 1,730 kJ mol⁻¹ nm⁻¹. All 29,047 retained nonbonded exceptions,
particle parameters, masses and 34,113 retained bonded terms matched the
converted full source in the checks performed. A post-hoc charge audit found
approximately 3.5×10⁻⁷ e net charge. These checks do not establish that a
cropped or minimized patch is equilibrated, symmetric or scientifically
representative.

## Capture and observed behavior

The recorded profile used direct Ewald, a 10 Å cutoff, the diagnostic pressure
parameters, seeded CSVR and two 0.1 fs steps. On this host, preparation took
132.9 s with a peak individual child RSS of 500 MiB; the retained capture took
7.6 s with a peak individual child RSS of 267 MiB, using four Rayon threads.
These measurements include different work and contention, and are not scaling
or peak aggregate-memory guarantees. The raw trajectory, full input snapshots,
records and analysis are retained locally in
`dev_archive/generated/popc-patch-smoke-20261108/`, which is ignored by Git.
Reverification requires those files and the executable with the recorded hash;
local hashes are not authenticated attestations.

Later on 2026-11-08, the release executable was rebuilt during subsequent
experiments. Its current hash no longer matches this record, and the original
executable was not retained. `verify-diagnostic` therefore now rejects a fresh
verification with an executable-mismatch error. The saved successful
verification is historical evidence, not a currently reproducible full check.
The recorded data and hashes remain available; retaining the exact executable
outside version control is needed for future durable re-verification.

The in-plane area changed from 967.19 to 948.64 Å² between the two frames, a
1.92% decrease in 0.1 fs. Among 5,266 checked hydrogen bonds, the largest
relative distance deviation from its target was 2.9×10⁻⁷ initially and
9.64×10⁻³ in the final capture. Algebraically undoing the last recorded affine
cell scaling reduced the final maximum deviation to 4.15×10⁻¹². This supports
the explanation visible in the current experimental sequence: coordinates are
scaled **after** position constraints are applied. It does not establish why
the pressure feedback generated such a large scale change. Water H–H geometry
and intermediate projection states were not assessed in this audit.

The run emitted 104 potential warnings. The general `System.check` code checks
atom-type potentials and does not account for index-addressed Amber bonded
potentials; pairs involving zero-LJ water hydrogen also generate warnings.
The Amber importer did not report its separate missing-prmtop-parameter
warning. This explains why the generic warnings cannot be read as a list of
missing Amber terms, but does not independently validate all forces.

An exploratory same-Amber-input, single-configuration comparison with OpenMM
gave Gumol-minus-OpenMM energy differences of −40.11 and −60.77 kJ/mol for
nominal Ewald tolerances 10⁻⁵ and 10⁻⁷ respectively, with force-component RMS
differences of 3.34 and 2.72 kJ mol⁻¹ nm⁻¹. Bond, angle and torsion energy
components agreed; the remaining discrepancy is in the combined nonbonded
component. These tolerances need not generate identical Ewald parameters in
the two engines, and no acceptance limits were set in advance. The discrepancy
and convergence behavior require investigation; neither result is a scientific
pass. The tighter calculation was a post-hoc diagnostic.

The [machine-readable evidence](popc-patch-smoke-evidence.json) includes hashes,
resource measurements, the fixture audit, cell series, constraint audit and
static comparisons. The [protocol](POPC_PATCH_SMOKE_PROTOCOL.md) records the
initial selection and engineering checks, including its post-hoc amendment.
The Python preparation tests passed, as did the caller-pinned
`verify-diagnostic`, offline analysis, verified cell export and inspection.

Next, isolate the nonbonded discrepancy and test the pressure/constraint
sequence on matched states, including a projection after scaling and a reference
comparison. Do not change scientific defaults or treat the current capture as
a valid membrane trajectory based on finite output alone.
