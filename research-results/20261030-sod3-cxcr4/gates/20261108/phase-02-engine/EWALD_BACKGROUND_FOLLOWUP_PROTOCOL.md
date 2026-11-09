# Charged Ewald background hypothesis: held-out follow-up

After observing the charged-state failure, test the proposed uniform-background
explanation prospectively on the different orthorhombic cell `(41,48,83)` Å
and the pre-existing frame-1 coordinate template, containing pairs at 9.9 and
10.1 Å. Use charges `(.9,-.9,.5,-.5,.2,q6)`, with `q6 = -.2, .3, -.7, .8,
-1.2`, giving net charges 0, +0.5, -0.5, +1 and -1 e. Use the same isolated
revised Ewald diagnostic, cutoff and 1e-5 requested accuracy. The uncorrected
solver results remain the primary observations; do not reclassify the earlier
failures.

For each case compare energy and forces with independently constructed OpenMM
Reference at 1e-10. Derive each diagonal virial from central OpenMM affine
strain at `5e-5` and `1e-4`. Require reference energies at 1e-9 and 1e-10
to agree within `1e-7 kJ/mol`, derivative steps within `1e-4 kJ/mol`, and
all force components within `0.01 + 1e-4 |Fref|`. Verify pair cutoff
membership does not change under strain. Compute the hypothesized uniform
background energy `B=-C*pi*Q^2/(2*alpha^2*V)`. Test whether both
`Gumol_energy + B - reference_energy` and every component of
`diag(Gumol_virial) + B - reference_virial` are at most `0.002 kJ/mol` in
absolute value. Require finite, complete results for all five charges.
Retain the uncorrected errors, residuals, inputs, selected parameters, hashes,
reference convergence and failures. The diagnostic is not authorization to
change Gumol defaults, and it does not validate PME, GPU, off-diagonal virial,
constraints, membrane physics or production ensembles.
