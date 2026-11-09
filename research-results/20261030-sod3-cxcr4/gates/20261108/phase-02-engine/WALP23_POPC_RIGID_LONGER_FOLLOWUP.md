# Longer rigid-water WALP23/POPC cleanup

The [first corrected 75-iteration attempt](walp23-popc-rigid-preparation-20261109.json)
enforced all 24,867 constraints and decreased energy, but failed the
predeclared 2,500 kJ/mol/nm maximum-force screen at 2,611. It wrote no
accepted restart. Repeat from the same prior coordinates with the same water
targets, forces, restraints, screening limits, CPU and 4 GiB virtual address
limit, but allow 100 iterations and a 240-second wall limit. Preserve the
failed attempt and verify any resulting restart separately. This is a
failure-motivated follow-up, not an independent confirmation or a claim that
the minimizer reached its target force tolerance.
