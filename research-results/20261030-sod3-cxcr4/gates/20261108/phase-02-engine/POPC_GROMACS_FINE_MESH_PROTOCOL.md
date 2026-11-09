# Full POPC finer-mesh reference follow-up

The [first numerical comparison](popc-source-gromacs-residue-followup.json)
found that all Gumol force components passed the target comparison against
the 0.04 nm GROMACS mesh, but 400 reference force components failed the
stricter convergence check between 0.05 and 0.04 nm meshes. This is a failed
reference-convergence gate, not a pass. Preserve that result and its original
setup failure.

Repeat the independently configured GROMACS source-topology calculations at
0.03 and 0.025 nm target mesh spacing, retaining order 6, requested 1e-9
Ewald accuracy, flexible waters and every other setting, limit, and resource
bound from the original protocol. Reuse the exact hash-verified Gumol output
and previously computed missing-pairs control; compare each to the new finer
reference using the original limits. Require all new reference convergence,
energy, force and negative-control checks to pass. This is a targeted
follow-up on the same initial full-system configuration, not an independent
physical membrane or trajectory validation.
