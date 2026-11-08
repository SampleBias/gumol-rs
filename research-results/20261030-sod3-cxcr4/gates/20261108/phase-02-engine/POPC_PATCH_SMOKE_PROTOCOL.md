# Small POPC patch: engineering smoke protocol

This is a short engineering test, not a membrane benchmark or production
protocol. Select whole lipid and water molecules from the pinned converted
source using phosphorus and oxygen anchors in the lower half of each lateral
box axis. Preserve the original box height. Retain complete molecules, unwrap
each through its bonds using the original periodic cell, and record the source
atom mapping and selections. The new periodic seams are artificial.

Require at least eight lipids in each source-z-median leaflet, a leaflet-count
difference no greater than four, and at least 20 waters per retained lipid.
The initial crop had a severe periodic heavy-atom overlap, so relax the fixed
cell using OpenMM CPU, PME with 1 nm cutoff, hydrogen-bond constraints and rigid
water, tolerance 10 kJ mol^-1 nm^-1 and at most 1,000 minimization iterations.
Reject non-finite or non-decreasing energy, inter-molecular heavy-atom
distances below 2.0 Å, and maximum atomic force above 5,000 kJ mol^-1 nm^-1
after minimization. These are engineering sanity screens, not evidence of
equilibration or a validated bilayer. Compare every retained particle and
nonbonded exception parameter to the pinned full Amber conversion.
After the capture, an additional exploratory check compared retained masses
and valence terms and required total charge within 0.001 e of zero; that
neutrality threshold was selected after inspecting the patch, not prospectively.

Use the bounded larger profile, two 0.1 fs steps, direct Ewald and a 10 Å
cutoff, velocity initialization at 303.15 K with seed 11, CSVR at 303.15 K
and seed 31 with relaxation 1000 steps, and one unwrapped TRR frame per step.
The fixed diagnostic pressure parameters are those of profile version 2, not
membrane production settings. Record wall time and maximum per-process child
RSS for the capture; do not infer a general scaling law or memory guarantee.
Follow with offline analysis and independently pinned verified cell export.
Record failures and do not interpret partial output as a completed capture.

The crop changes the periodic environment and minimization is not
equilibration. Neither the structure nor this capture passes the POPC, WALP23,
independent application-validation or Phase 2 production gates.
