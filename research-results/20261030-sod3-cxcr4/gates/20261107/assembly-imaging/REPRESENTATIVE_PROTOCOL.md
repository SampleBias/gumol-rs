# Expanded synthetic assembly comparison protocol

Declared before running this comparison. Use the deterministic fixture in
`fixtures/assembly_representative_reference.json`: a three-component and a
four-component compact assembly in a 30 Å orthorhombic cell, each component
having four equal-mass bonded atoms and three bonds. Generate five frames from
the recorded centers, local offsets, fixed translations and fixed non-rigid
per-frame deformations. Wrap coordinates into the primary cell. The first
unwrapped frame is the common fit reference. These small artificial structures
are more complex software fixtures than the earlier two-atom components; they
are not prepared SOD3 or CXCR4 models.

Run pinned GROMACS 2024.5 `trjconv -pbc whole`, then `-pbc cluster`, followed
by GROMACS Rg, fitted RMSD and fitted per-atom RMSF. Compare with Gumol's
explicit linked assembly using the same frames, bonds, masses and fit atoms.
Equal masses make the two fitting weight conventions equivalent here. Check
every reconstructed position relative to the root, all bond and link vectors,
all five per-frame Rg and RMSD values, and every selected atom's RMSF.

Before observing outputs, set componentwise root-relative, bond and link-vector
limits of `0.021` Å and observable limits of `0.02` Å, matching the earlier
GRO-based comparison. Three-decimal-nm GRO has 0.01 Å coordinate resolution;
the limits are software-fixture tolerances, not scientific thresholds. Reject
missing, non-finite, reordered or degenerate outputs, link violations and
shape mismatches. Record the exact inputs, output hashes, versions, commands,
numerical differences and whether the two imaging policies selected the same
relative images. If an engine fails or chooses another image, report the result
as failed or partial; do not change the fixture or tolerance to manufacture a
pass. Require the reference RMSD and RMSF series to exceed `1e-4` Å at least
once so that the fixture exercises motion above printed-text precision.

This is a static coordinate-processing comparison only. It does not simulate a
real protein, validate a force field, establish statistical sampling, test
triclinic cells, periodic SASA, restart or production readiness.
