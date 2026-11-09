# Synthetic cutoff-jump correction for finite-strain pressure

The related POPC pressure follow-up uses very small strains to avoid cutoff
crossings; at least two components failed its predeclared convergence or
comparison limits. Preserve the entire follow-up and its failures. Before
applying any correction to POPC, test a separately implemented cutoff-jump
correction against independent OpenMM Reference calculations on synthetic
periodic two-particle systems.

Use two monatomic molecules in an orthorhombic cell, with nonzero charges
and Lennard-Jones parameters, a 1 nm sharp cutoff, direct Ewald at requested
accuracy 1e-10, no switching, no dispersion correction and no exceptions.
Place the pair just inside the cutoff in one case and just outside in another.
Strain the x cell axis and monatomic centroids at ±1e-4 and ±5e-5, causing
exactly one direct-space cutoff crossing in each case. Independently compute
the missing direct-space pair energy on the cutoff-excluded endpoint using
Lorentz–Berthelot LJ mixing plus the Ewald `erfc(alpha*r)/r` term; use
`alpha = sqrt(-log(2*tolerance))/cutoff` and record the numerical Coulomb
constant and all parameters. Subtract the resulting jump from the measured
OpenMM energy difference before calculating the pressure derivative.

Compare corrected pressures at both larger strains against a no-crossing
reference at ±1e-8 and ±5e-9, requiring each corrected value to be within
0.01 bar of the tighter no-crossing result and the two no-crossing results
to agree within 0.01 bar. Require at least 0.1 bar error for the uncorrected
larger-strain pressure as a negative control. Verify endpoint pair
membership, coordinate and box restoration, finite values, and both crossing
directions; record energies and component corrections. Include an independent
scalar pair-energy test and a control that zero correction cannot pass.

This is only a synthetic validation of a proposed discontinuity accounting
method. It does not change force fields, repair Ewald/PME virial, validate a
POPC pressure or membrane, establish Ewald convergence, or authorize a
production ensemble.
