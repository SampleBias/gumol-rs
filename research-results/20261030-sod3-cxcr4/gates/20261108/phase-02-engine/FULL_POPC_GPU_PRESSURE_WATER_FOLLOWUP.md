# Full POPC GPU pressure follow-up with rigid-water degrees of freedom

The [initial setup](full-popc-gpu-pressure-20261109.json) rejected the
20,736 OpenMM constraint count because the imported system omitted water H–H
constraints. Repeat the same one-step diagnostic and resource limits with
25,856 frozen degrees: 20,736 constrained bonds plus 5,120 water H–H
distances, subject to the separate rigid-water import audit passing. Preserve
the original failure. No other physical or numerical settings change.

The resulting comparison, if it runs, remains a diagnostic single step; it
does not establish production settings, membrane equilibrium or an ensemble.
