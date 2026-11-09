# Audit rigid-water constraints on the full POPC and WALP23/POPC imports

The full POPC GPU pressure setup rejected the 20,736-constraint degrees-of-
freedom count derived from OpenMM `AmberPrmtopFile.createSystem(HBonds,
rigidWater=True)`. Preserve that failed run. Count the experimental Gumol
constraints without stepping for the original full POPC and the separately
prepared WALP23/POPC topology. Independently inspect the OpenMM constraint
lists and topology water molecules. Require a one-to-one correspondence of
the difference with missing water H–H pairs. For every HOH residue, verify
its isolated O/H/H topology, two existing O–H constraint targets and unique
harmonic angle target, and construct the missing H–H target by the cosine law.
Reject duplicate, ambiguous, changed or unexpected constraints. Compare the
corrected OpenMM total to Gumol's count. Measure, but do not retroactively
accept, the H–H geometry of the prior WALP23/POPC restart.

Pin inputs, executable, reference result, scripts and output, bound each
worker to 2 GiB virtual address space and 180 seconds, and retain failures.
This audits constraint membership and water targets for these inputs only;
count agreement is not a full pair-by-pair comparison with Gumol or proof of
dynamical, pressure or ensemble correctness.
