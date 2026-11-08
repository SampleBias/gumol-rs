# Post-hoc axis-vector audit

After observing axis-permutation failures, reconstruct each recorded finite
Gumol reciprocal-vector set and evaluate its energy and forces using the
independent NumPy formula used by the converged reference. Require agreement
with each corresponding Gumol snapshot within 1e-8 kJ/mol in energy and
1e-7 kJ/mol/nm per force component. For each permutation, map reciprocal
indices back to the original axes, canonicalize the sign of each ±k pair,
and count the symmetric difference from the unpermuted set.

This post-hoc audit identifies whether the finite vector sets explain the
observed results; it does not establish convergence or validate a proposed fix.
