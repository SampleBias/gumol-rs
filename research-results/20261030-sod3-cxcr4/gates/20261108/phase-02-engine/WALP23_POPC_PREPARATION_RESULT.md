# Exploratory WALP23/POPC preparation result

**Correction, 9 Nov 2026:** The OpenMM Amber system used below did not create
the H–H distance constraint for any of its 5,109 waters, despite the requested
`rigidWater=True`. Its 19,758 checked constraints therefore cover hydrogen
bonds but do not establish rigid-water geometry. The first and longer
restarts and their read-back checks are **not accepted as rigid-water
preparations**. Gumol's experimental constraint inventory has 24,867
constraints on this topology. The earlier record remains below as the result
of the system actually constructed; references there to rigid water describe
the intended setting, not the constraints actually applied.

The repaired assembly underwent a bounded, fixed-cell OpenMM CPU preparation
with restrained peptide heavy atoms, hydrogen-bond constraints and rigid
water. The [first](walp23-popc-preparation.json) and [second](walp23-popc-preparation-memory-followup.json)
attempts failed at initial energy evaluation under a 2 GiB virtual address
space cap; both failures are retained. With the same scientific settings and
screens but a 4 GiB virtual cap, the [follow-up](walp23-popc-preparation-budget-followup.json)
passed the coarse preparation checks in 124.1 seconds, with peak resident
memory of 1,460,468 KiB. The candidate restart is retained in the ignored
`dev_archive/generated/walp23-popc-preparation-budget-followup-20261108/`
directory and is pinned in the report; it is not a tracked production input.

The restrained potential fell from −287,382 to −366,560 kJ/mol. The minimum
intermolecular heavy-atom distance was 2.528 Å, and the largest unprojected
force was 4,869 kJ/mol/nm, close to the coarse 5,000 screen. The maximum
relative error over 19,758 constrained distances was 7.74e-6. A separate
[serialized restart check](walp23-popc-restart-check.json) confirmed finite
coordinates, cell and constraints after writing, with maximum error 7.72e-6.

The minimizer was capped at 50 iterations; these screens do **not** establish
convergence to its target force tolerance. The idealized peptide, insertion
cavity and restrained preparation have not been physically validated. No
thermostat or pressure trajectory, membrane equilibration, observable,
production setting or ensemble has been accepted on this evidence.

A [second 50-iteration attempt](walp23-popc-preparation-second-stage.json)
from the checked restart reduced the maximum force to 2,844 kJ/mol/nm but
failed its separately prespecified 2,500 limit. It wrote no accepted restart.
The separately documented [75-iteration follow-up](walp23-popc-preparation-longer-followup.json),
restarting from the same first-stage coordinates, passed that screen: energy
decreased from −366,559 to −379,610 kJ/mol, maximum unprojected force was
1,950 kJ/mol/nm, and the minimum intermolecular heavy distance was 2.542 Å.
The maximum relative constraint error was 2.20e-7 before serialization and
3.13e-7 in the [read-back check](walp23-popc-longer-restart-check.json). The
run took 129.3 seconds and peaked at 1,457,476 KiB RSS under the 4 GiB
virtual limit. Its restart is pinned in the report and retained in the ignored
`dev_archive/generated/walp23-popc-preparation-longer-followup-20261108/`
directory. It is still a restrained, incompletely characterized preparation,
and the follow-up was motivated by the earlier failure rather than being a
held-out confirmation.
