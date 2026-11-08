# Phase 2: predeclared bonded energy and force comparison

**Declared before the comparison.** This is the first small development check
under the user-approved [Phase 1 criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md).
It does not establish Amber import, force-field, protein, membrane, production,
GPU, independent application validation or study readiness.

## Fixture and representations

Use the committed `bonded-force-fixture.json`: five neutral 12 u atoms in one
bonded chain, four listed configurations, a fixed 3 nm cubic box, no charge,
no LJ energy, no constraints, thermostat or barostat. Bonds, one angle and
one proper periodic torsion are explicitly listed in that fixture. Construct
Gumol's indexed interactions directly from the fixture. Independently write a
GROMACS topology from the same values and input GRO coordinates at 0.001 nm
precision. The fixture coordinates are exact multiples of 0.001 nm, so this
format does not intentionally alter the listed positions. Compare GROMACS
zero-step CPU calculations using the pinned 2024.5 double-precision build;
record both actual executable and shared library hashes, version and commands.

The first configuration is the energy-change baseline. No frame is selected
or rejected after seeing forces. All four configurations, all 15 force
components and each separately matched bond, angle and torsion energy change
must be finite and accounted for. Require the fixture's atom order, named
components, force array shapes, input identities and output units to match.
Extract force components in kJ/mol/nm and component energies in kJ/mol using
full-precision GROMACS output; compare at the same coordinates, and verify the
run output contains the expected number of values. Report absolute energies
as diagnostic observations; the approved energy gate applies to change from
baseline separately for each component.

For every force component require `abs(Gumol − GROMACS) <= 0.01 +
0.0001 * abs(GROMACS)` kJ/mol/nm. For every matched energy change require
`abs(ΔGumol − ΔGROMACS) <= 0.01 + 0.00001 * abs(ΔGROMACS)` kJ/mol.
Record every comparison, maximum errors and threshold margins. Any non-finite,
missing, mismatched, ambiguous or failed command is an error, not a pass.
Preserve disagreements; do not alter fixture or tolerances after observing
results to obtain a pass. The user approved the broader engineering criteria
before these fixture-specific cases were chosen; the thresholds were themselves
formulated after earlier historical diagnostics, so the results are not a
blinded or fully independent scientific acceptance study.

The GROMACS run is an independent code implementation, but both programs use a
shared fixture and the same potential choices. The short static chain omits
solvent, electrostatics, pair forces, Amber import, constraints, pressure,
dynamics and experimental reference data. A pass is only for these cases. No
continuous simulation or study pilot is run. GROMACS and output artifacts stay
in temporary storage; only the fixture, protocol and compact result record are
retained in the repository.

## Harness hardening after the initial run

The initial four-frame run passed and is retained as
`bonded-force-initial.json`. After inspecting its GROMACS output, the harness
was changed to retain and require the energy-column legends and units rather
than assuming the selected columns were ordered correctly. The evidence source
inventory was also expanded to all Rust files in `gumol-core/src`. The fixture,
underlying calculations and acceptance limits were not changed. The recorded
repeat uses the explicit legend check; the initial record's source hashes refer
to the pre-hardening harness and protocol.
