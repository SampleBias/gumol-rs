# Independent XML-to-Amber protein/water static comparison

Use the OpenMM distribution's `test.pdb` villin-in-water structure as an
independent protein/water test system, not as a model of SOD3 or WALP23.
Construct its reference directly with OpenMM's Amber ff14SB and TIP3P XML
templates, with no constraints, a 1 nm cutoff, no dispersion correction and
no center-of-mass remover. Generate an Amber topology from the independently
parameterized XML system with ParmEd. Compare the imported atom order, masses
and charges to the XML system, and evaluate Gumol's actual order-6 PME Amber
path at requested accuracy 1e-9 and 0.5 Å mesh spacing. The engines must use
the same positions read back from the serialized Amber coordinates; this
prevents coordinate rounding from masquerading as a force-field error.

Use the supplied structure and two deterministic, independently seeded small
coordinate perturbations; they are related static configurations, not three
independent preparations. Compare all force components to independently
parameterized OpenMM Reference direct Ewald at 1e-10 using
`0.01 + 0.0001 |reference|` kJ/mol/nm. Compare absolute energy and the two
energy changes against `0.01 + 0.00001 |reference|` kJ/mol. Check convergence
against 1e-9 direct Ewald, requiring at most `1e-5 + 1e-7 |reference|` per
force component and `1e-5 + 1e-7 |reference energy|` in kJ/mol. Require
finite results, matching atom counts, and no missing output. Use a reference
control with all charges halved, including exception charge products, and
require at least one force component to exceed the comparison limit.

Record source and output hashes, versions, commands, all errors, maximum RSS,
and time. Bound each computational child to one CPU thread, 2 GiB address
space, and 120 seconds. Preserve any failure. This evaluates one unrestrained
protein/water topology and its particular XML-to-Amber conversion, not the
complete force-field inventory, constraints, a membrane, WALP23, metal sites,
the actual study systems, GPU, or production ensemble sampling. The FF14SB
choice is a test input, not a study force-field decision.
