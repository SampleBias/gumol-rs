# Independent XML-to-Amber protein/water comparison

Three related 8,867-atom villin/water configurations passed the
[predeclared static comparison](VILLIN_XML_AMBER_INDEPENDENT_PROTOCOL.md).
The OpenMM Reference system was constructed directly from ff14SB and TIP3P
XML templates; ParmEd separately exported an Amber topology, which Gumol
imported and evaluated with order-6 PME. Both engines used the serialized
coordinates, and the reference used converged direct Ewald. This tests the
conversion and engine combination on a protein and water rather than relying
on two engines reading the same Amber topology.

The initial preparation [failed](villin-xml-amber.json): ParmEd used
element-derived masses, differing from the XML system by up to 0.0055 Da.
After explicitly copying the XML masses, the [first follow-up](villin-xml-amber-mass-followup.json)
passed the atom checks but encountered a harness error before force
evaluation. The [second follow-up](villin-xml-amber-parsed-followup.json)
parsed the tolerance correctly and passed: all atom names and residue names
matched, the maximum mass difference was zero and the largest charge
difference was 2.20e-9 e. All 79,803 force components across the three
configurations met their limits; the largest error was 0.00291 kJ/mol/nm.
Both energy-change errors were below 1.34e-5 kJ/mol, against limits of at least
0.0101 kJ/mol. Halving the reference charges and exception charge products
caused 26,590 of 26,601 force components to exceed the reference limit.
The two Ewald accuracies agreed within the declared convergence limits.

All 11 preparation, reference and Gumol subprocesses completed within the
120-second and 2 GiB address-space limits; the largest peak RSS was 193,948
KiB. The report pins inputs and output hashes; the built diagnostic is also
retained with the generated inputs. Comparator tests reject non-finite and
malformed arrays and a single failing component hidden among large forces.

The configurations are small perturbations of one supplied villin structure.
They are not independent preparations, and villin is not SOD3 or WALP23.
This does not validate metal-site chemistry, lipid conversion, constraints,
pressure, GPU execution, dynamics, or an ensemble. The two setup failures and
their prior source versions are retained; the mass-preserving preparation is
an explicit part of this comparison, not an automatic property of ParmEd.
