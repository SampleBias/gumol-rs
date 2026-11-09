# Full POPC GROMACS finite-strain pressure cross-check

After the matched-state original-topology virial comparison passes, test its
normal-axis molecular pressure using independently evaluated GROMACS potential
energies under plus/minus 1e-5 and 5e-6 molecular-centroid strains. Use the
same saved pre-step state, full source topology, flexible water, double
precision, 0.025 nm PME target spacing, 1 nm unshifted cutoffs and no
dispersion correction. Reconstruct and translate whole molecules as specified
by the chosen centroid convention. Serialize G96 positions and box lengths to
9 decimal places in nm, and verify GROMACS read-back modulo the strained cell
to 1e-7 nm. Use the saved center-of-mass kinetic contribution.

Unshifted nonbonded cutoffs can introduce finite jumps during a strain. For
each size, exhaustively identify ordinary non-exception pairs whose membership
changes relative to the base state. Use the source-validated Amber particle
parameters, the GROMACS Ewald real-space beta satisfying
`erfc(beta * 1 nm) = 1e-9`, and the actual rounded endpoint positions and
cells to correct the two energy differences back to baseline cutoff
membership. Fail on ambiguous cutoff membership, unsupported nonbonded
settings or missing parameters. Record every crossing and its correction.
The same baseline-aware correction was independently tested in the earlier
synthetic cutoff investigation; this full-system application remains a
single-state follow-up.

Require the two corrected strain pressures to agree within
`0.1 + 1e-4*|fine|` bar and the finer result to agree with the matching
GROMACS virial reconstruction within `0.25 + 1e-4*|virial|` bar. These
prospective engineering bounds account for fixed-format coordinate rounding;
they are not production acceptance limits. Bound each child to 2 GiB virtual
address space and 180 seconds and retain all failures and hashes. A pass does
not establish trajectory behavior, a realistic pressure ensemble, GPU
accuracy over time or membrane observables.
