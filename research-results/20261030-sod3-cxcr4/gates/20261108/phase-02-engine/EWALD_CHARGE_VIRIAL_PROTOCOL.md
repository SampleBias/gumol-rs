# Charged-cell Ewald energy, force and virial investigation

Prospectively investigate static six-particle systems using the isolated
revised research candidate at requested accuracy `1e-5`, cutoff 10 Å, and
orthorhombic boxes `(37,46,92)` and `(44,59,67)` Å. Use the existing frame 0
template and two charge patterns `(.9,-.9,.5,-.5,.2,-.2)` (net zero) and
`(.9,-.9,.5,-.5,.2,.3)` (net +0.5 e). All particles are unbonded and have
zero Lennard-Jones energy. These configurations are synthetic and reuse
previous geometry; the charged pattern is not a study model.

Compare energies and every force component against independently constructed
OpenMM Reference direct Ewald at `1e-10`, using the prior bounds
`0.01 + 1e-5 |Eref|` kJ/mol and `0.01 + 1e-4 |Fref|` kJ/mol/nm. Compare each
diagonal atomic virial component to minus the central derivative of OpenMM
energy under affine axis strain, with strain steps `1e-4` and `5e-5`; require
those references to agree within `1e-4 kJ/mol` and the Gumol result to agree
within `0.01 + 1e-4 |Wref|` kJ/mol. Recompute OpenMM energy at `1e-9` and
`1e-10` for every strained state and require energy convergence tighter than
`1e-7 kJ/mol` so numerical differentiation has a meaningful error bound.
Keep the strain small enough that no real-space pair crosses the 10 Å cutoff.

Report net charge, selected alpha and reciprocal index, all signed differences,
input hashes, OpenMM version and failures. A charged-state discrepancy must
not be repaired or subtracted before evaluating the primary gate. As a
post-comparison diagnostic only, evaluate the uniform-background Ewald term
`-C*pi*Q^2/(2*alpha^2*V)`, in consistent Å and kJ/mol units, against any
energy and diagonal virial differences. This is not a claim that changing
charge treatment is appropriate for the study. Neutral checks and a nonzero
charge sensitivity control must be reported separately; no case may be
accepted if its reference convergence or data shape checks fail. These tests
do not validate PME, GPU, the full tensor, constraints, pressure coupling,
membrane simulations or production use.
