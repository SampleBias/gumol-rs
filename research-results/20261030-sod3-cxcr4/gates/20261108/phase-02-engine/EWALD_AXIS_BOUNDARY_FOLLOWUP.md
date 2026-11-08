# Post-hoc reciprocal-index boundary audit

After the axis experiment and finite-vector reconstruction, remove from each
reconstructed set every vector with any integer coordinate of magnitude
`kmax`. Canonicalize ±k and rotate indices back to the original axes. Check
that the resulting index sets agree across all six permutations and that
their independently evaluated energies and rotated-back forces agree within
1e-8 kJ/mol and 1e-7 kJ/mol/nm, respectively.

This isolates the effect of the asymmetric finite index boundaries. Removing
boundary vectors is only an analytical control: it is not an accuracy fix and
must not be wired into the solver. This check is post-hoc, not a held-out test.
