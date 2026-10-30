# SOD3 and CXCR4: static structure analysis

This is an analysis of one deposited coordinate model per protein, not an MD
study. It does not measure protein dynamics, radiation damage, catalytic
activity, CXCR4 signaling, MSC behavior or therapeutic efficacy.

## SOD3

For 2JLP chain A, residues 38–205, the 168 Cα positions have a radius of
gyration of **15.036 Å**. The deposited Cu alternate A and Zn are **6.654 Å**
apart. Cu to His96 ND1, His98 NE2 and His163 NE2 distances are 2.165, 2.029
and 2.077 Å respectively. The four recorded Zn-to-ligand distances range from
1.993 to 2.144 Å. These values describe the deposited geometry, not measured
stability or enzyme activity.

## CXCR4

For 3ODU chain A, deposited receptor residues 27–319, the 293 Cα positions
have a radius of gyration of **21.526 Å**. The deposited structure retains
the L125W engineered mutation. The receptor's Ser229 C and Lys230 N are
**9.872 Å** apart where the T4 lysozyme insert was removed. Residues 2–26 are
unresolved. The receptor is not simulated or evaluated in a membrane here.
The receptor view assigns residues 230–319 to display chain B to preserve the
visible break; they are chain A in the source.

The Cα radii describe different truncated constructs and are not a comparison
of their stability or fitness. Distances are computed from unmodified deposited
coordinates using alternate location A where applicable. Cα radii use equal
weights; the same-element Cα atoms have equal masses. No inference is made
from one structure per protein.

## Artifacts and method

- `static-analysis.json` contains atom counts, coordinate checksums, all
  measured distances and definitions. Run `python3 analyze_static.py` to
  reproduce it from `source/2jlp.pdb` and `source/3odu.pdb`.
- `views/sod3-cartoon-fixed.png` and `views/cxcr4-cartoon-fixed.png` are
  Gumol Viz screenshots, captured after the viewer update and visually checked.
  Their side panels obscure part of each scene. These show static structures.
- See `README.md` for earlier validation gates and the remaining work before
  production trajectories, RMSD/RMSF, replicate statistics and stress
  comparisons can be analyzed.
