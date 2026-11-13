# Descriptive WALP23 structure diagnostic

The separate [analysis script](../../../../../scripts/phase2_walp_structure.py)
is specified for the prepared WALP23/POPC topology and saved JSON-lines
coordinates. It is not part of the running water or membrane-pilot inputs and
does not modify them. It checks for exactly one `GWW(LA)8LWWA` sequence;
residue ordinals below exclude the terminal caps.

- Unwrap consecutive CA atoms using orthorhombic minimum images. Define the
  peptide axis from the mean CA coordinates of residues 4–6 to residues
  18–20; report the acute angle to the box z-axis and the axis length.
- Report backbone phi and psi angles for residues 2–22 using minimum-image
  bond vectors. Angles are descriptive; no helicity classification is set.
- Identify POPC phosphorus atoms and initialize equal leaflet labels from the
  first frame using the existing membrane diagnostic. For the NE1 atom of
  each tryptophan (residues 2, 3, 21 and 22), report signed z displacement
  from each circular leaflet mean and the absolute displacement to the nearer
  mean under periodic boundaries.

These measurements assume an orthorhombic box, a bilayer normal along z,
unchanged leaflet membership and sufficient box size to unwrap neighboring
CA atoms. The [reference review](WALP_REFERENCE_CANDIDATES_20261112.md)
provides qualitative context but no numerical acceptance thresholds; a
fluorescence measurement is not a direct geometric distance. These quantities
and their definitions do not prove equilibrium, peptide stability or agreement
with an experiment. Any production criteria require a justified comparison and
must be fixed before inspecting the production results.

## Workflow check

Nine frames from the existing eight-step WALP pressure control were extracted
after verifying the original capture and topology against its manifest. The
analysis completed with all nine frames and recorded equilibration as not
assessed. The initial and final axis tilts were approximately 3.0378° and
3.0390°; these closely spaced values describe only this idealized starting
structure over eight femtoseconds, not an equilibrium estimate. The output
manifest SHA-256 is
`19f0debd4810cff1761f74dde1860a580b9c3acd14e4341ac6f1319dbc6c41ec`.
Unit tests cover torsion sign, periodic-image invariance and broken CA chains;
one independent OpenMM Reference-platform torsion agreed with the diagnostic
to numerical precision. These checks do not establish physical sampling.
