# Capped WALP23/water static force-field comparison

The [cleaned, capped WALP23 scaffold](WALP23_SCAFFOLD_RESULT.md) was placed
in a cubic TIP3P water box as a separate engineering fixture. The resulting
system has 16,609 atoms, including 5,412 waters, and a 5.5852 nm cell.
OpenMM constructed the reference directly from ff14SB/TIP3P templates; ParmEd
separately exported Amber, preserving particle masses, for Gumol's CPU PME
import. Both arms evaluated the same serialized coordinates. Atom names and
order matched; maximum mass error was zero and maximum charge error was
2.20e-9 e.

The [predeclared comparison](walp23-water-xml-amber.json) passed: all 49,827
Gumol force components met their limits against converged OpenMM Reference
direct Ewald. The largest component difference was 0.00325 kJ/mol/nm and the
energy difference was 0.0656 kJ/mol against a 1.232 kJ/mol limit. The two
reference accuracies differed by at most 4.83e-6 kJ/mol/nm per force
component and met the reference convergence checks. Halving the reference
charges caused 49,825 force components to exceed the force limit.
All subprocesses met the 180-second and 2 GiB address-space limits; the
largest peak RSS was 348,416 KiB.

The [required-device GPU follow-up](walp23-water-gpu.json) also passed all
force components against both the retained CPU and OpenMM results. Pair and
Coulomb counters each recorded one device evaluation and no fallback. The
largest difference was 8.09e-8 kJ/mol/nm against CPU and 0.00325 kJ/mol/nm
against OpenMM. Coulomb energy, forces and all nine atomic virial components
also passed the separate CPU/GPU interface checks. The run took 15.2 seconds
and 890,392 KiB peak process RSS on the GTX 1650; VRAM was not measured.
Bonded terms, corrections and the PME reciprocal mesh remain on the CPU.

This is one idealized, water-only static state of the correctly capped peptide.
It does not represent the required membrane condition or validate peptide
insertion, lipid/protein compatibility, thermostat or pressure dynamics,
tilt, membrane observables, ensemble sampling, or production settings.
The ff14SB choice is a test input, not a production force-field decision.
