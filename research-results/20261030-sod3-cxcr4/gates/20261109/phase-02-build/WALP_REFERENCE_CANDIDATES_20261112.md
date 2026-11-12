# WALP23 reference candidates — 12 November 2026

The local system contains one capped WALP23 peptide in 114 POPC lipids. Its
starting peptide is an idealized scaffold, not an equilibrated structure. The
references below are candidates for planning an independent peptide assessment;
they do not establish a numerical acceptance gate or validate the simulation.

## Same membrane type: tryptophan environment

[Pal et al. (2018)](https://pubmed.ncbi.nlm.nih.gov/30225736/) measured the
fluorescence of WALP23 in POPC membranes. They reported an average 6 nm red-edge
excitation shift for its four tryptophans, which they interpreted as evidence
of restricted interfacial environments. This supports checking whether the
simulated tryptophans reside near the two membrane interfaces. The measured
spectral shift is not a distance, helix tilt or direct equilibration test; do
not convert it to a geometric pass/fail cutoff without a justified measurement
model and matched experimental conditions.

## Orientation and helicity: useful context, different lipids

[Strandberg et al. (2004)](https://pubmed.ncbi.nlm.nih.gov/15189867/) used
solid-state NMR for capped WALP23 in phosphatidylcholine bilayers of several
thicknesses, observing a transmembrane alpha-helical conformation. Their
reported tilt values are for those experimental lipids, including di-18:1-PC,
not the POPC system here. They are not a POPC acceptance range.

[Holt et al. (2010)](https://pubmed.ncbi.nlm.nih.gov/20441750/) analyzed
WALP23 in DMPC using a dynamic model of peptide orientation and reported a
different tilt from an earlier NMR interpretation. This underscores the need
to match both lipid conditions and the measurement model before comparing a
simulated tilt to an experimental value.

## Next work

Before analyzing longer, independently seeded trajectories, specify the
peptide residue and atom selections, periodic-boundary treatment, bilayer
normal and observables for helix integrity, orientation and tryptophan position
relative to each leaflet. Record the experimental conditions and comparison
method, then establish justified criteria before looking at production results.
The bounded 1 ps engineering pilot can exercise these measurements but is too
short to establish equilibrium or validate this reference.
