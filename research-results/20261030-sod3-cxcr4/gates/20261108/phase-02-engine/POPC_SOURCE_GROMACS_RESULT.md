# Full POPC source-topology comparison

The complete 32,512-atom Lipid21 POPC/water configuration passed the
predeclared static energy and force limits against double-precision GROMACS
after a finer-mesh reference follow-up. GROMACS read the original Zenodo
topology directly, including its 45,568 explicit `[ pairs_nb ]` entries;
Gumol read the existing Amber conversion. The two engines used the same
coordinates and cell, flexible water, unshifted 1 nm cutoffs and no
dispersion correction. This checks the conversion against the original source
topology rather than relying on two readers of the same Amber file.

The [initial setup](popc-source-gromacs-reference.json) stopped because the
retained GROMACS executable could not find `residuetypes.dat`. The
[next attempt](popc-source-gromacs-residue-followup.json) completed and all
Gumol forces met their comparison limits, but 400 reference components
failed the stricter convergence check between the 0.05 and 0.04 nm meshes.
That is retained as a failure. A separately specified [finer-mesh follow-up](popc-source-gromacs-fine-followup.json)
used 0.03 and 0.025 nm target spacings and passed all reference convergence
checks. Its maximum reference force difference was 0.000467 kJ/mol/nm.

Against the finer reference, all 97,536 Gumol force components met the
`0.01 + 0.0001 |reference|` kJ/mol/nm limits. The largest absolute component
difference was 0.0141 kJ/mol/nm, and the RMS was 0.000712 kJ/mol/nm. The
absolute energy difference was 0.0296 kJ/mol against a 3.123 kJ/mol limit.
A deliberately incorrect source topology omitting the explicit pairs caused
51,379 force components to exceed the force limit, demonstrating sensitivity
to that previously missed interaction class. Atom positions and cell agreed
within 1e-7 nm before either comparison.

The original Gumol evaluation completed in 86.1 seconds with peak child RSS
730,292 KiB; the finest GROMACS calculation took 5.02 seconds with peak RSS
within the stated 2 GiB address-space bound. These are single static
measurements, not production throughput estimates. Comparator tests check
malformed and non-finite arrays and detect one failing component among large
forces. The original configuration and the two reference settings are not
independent membrane preparations. This result does not validate constraint
dynamics, pressure or NPT sampling, membrane observables, WALP23, other study
systems, or the complete force-field inventory.
