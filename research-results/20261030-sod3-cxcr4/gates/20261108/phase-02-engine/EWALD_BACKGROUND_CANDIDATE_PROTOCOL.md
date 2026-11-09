# Isolated uniform-background correction candidate

After the charged-cell hypothesis follow-up, prepare a separate research
source copy based on the revised Ewald rule. Add the uniform-background
energy `B=-pi Q²/(2 alpha² V 4 pi epsilon0)` and its isotropic virial `B I`
to direct Ewald's total and reciprocal interfaces, including molecular virial.
This explicitly chooses the uniform neutralizing-background convention only
inside the isolated research copy. Do not alter production solver code or
defaults. At fixed cell and charges the term is position independent; no
force change is expected.

Prospectively compare corrected and unchanged research binaries on box
`(47,53,71)` Å, frame 0, and net charges 0, +0.5, -0.5, +1 and -1 e using the
charge patterns from the previous follow-up. Compare both arms against
independently constructed OpenMM Reference at 1e-10. Apply `0.01+1e-5|E|`
and `0.01+1e-4|F|` to energy and every force component; compare all diagonal
virials to affine-strain reference using `0.01+1e-4|W|`. Verify the 1e-9 and
1e-10 reference energies agree to 1e-7 kJ/mol and the `1e-4` and `5e-5`
strain derivatives agree to 1e-4 kJ/mol. Require no cutoff crossings. Require
the corrected energy and diagonal virial changes from the unchanged arm to
match `B` within 1e-8 kJ/mol, and all forces to remain equal within 1e-8
kJ/mol/nm. Require all corrected cases to pass, and at least one uncorrected
nonneutral case to fail an energy or virial bound as a sensitivity control.
Record failed tests, reference convergence, values, source/binary hashes and
the exact patch. This does not validate PME, GPU, full virial, cell dynamics,
other boundary conventions, or production systems.
