# Exploratory WALP23/POPC independent static reference

After the repaired assembly and cross-type LJ audit pass, compare the same
unminimized combined state with an independently assembled OpenMM Reference
system. Build the peptide directly from the cleaned capped PDB and ff14SB XML;
build the retained membrane from the full source Amber system using the
recorded source-atom mapping, rather than reading the combined Amber topology.
Copy each constituent's particles, harmonic bonds/angles, periodic torsions
and explicit nonbonded exceptions into a new OpenMM system. Use
Lorentz–Berthelot cross mixing, the assembled serialized coordinates and cell,
a 1 nm cutoff, no dispersion correction and no constraints. The membrane
source Amber conversion is shared with this reference, but was separately
compared against the original GROMACS topology; this test independently checks
the peptide/environment merge and engine evaluation.

Require Gumol CPU order-6 PME at 0.05 nm target spacing and requested 1e-9
accuracy to match OpenMM Reference direct Ewald at 1e-10 for every force
component within `0.01 + 0.0001 |reference|` kJ/mol/nm and absolute energy
within `0.01 + 0.00001 |reference|` kJ/mol. Require the 1e-9 and 1e-10
direct-Ewald references to agree within `1e-5 + 1e-7 |reference|` for each
force component and energy in the respective kJ/mol units. Check finite data,
atom count, cell, and complete input hashes. The earlier failed exception merge
and the cross-pair parameter audit provide negative and positive controls for
the specific merge error; neither replaces the force comparison.

Use one CPU thread, a 2 GiB address-space cap and 180-second wall limit per
child. Preserve any reference or Gumol failures. This is one artificial,
unminimized starting configuration and cannot validate equilibration, peptide
tilt, lipid observables, constrained pressure, NPT sampling, production
settings or the WALP23/POPC scientific gate.
