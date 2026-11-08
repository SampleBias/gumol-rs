# Follow-up: omitted screened real-space shell

After the four-way split comparison, independently sum screened Coulomb
forces of non-exception particle pairs in the previously used POPC state for
`10 Å < r < min(cell lengths)/2`, using minimum-image distances and the two
tested alpha values. Exclude every OpenMM Amber electrostatic exception from
this ordinary-pair shell. Compare the low-minus-high-alpha shell forces to the
already recorded high-minus-low-alpha total force at kmax 48, including signed
component residuals. Record the energies, counts, exception handling, hashes,
maximum and RMS residuals. A close match supports the tail interpretation; it
does not prove that the neglected farther images and finite reciprocal sum
are negligible for arbitrary cells or systems. This is a post-hoc numerical
audit, not an independent force-field import or a prospective validation gate.
