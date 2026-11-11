# Reconstructed POPC frames against original GROMACS topology

The three constraint-projected POPC frames at 100, 300 and 500 ns were
compared with double-precision GROMACS 2024.5 using the original published
source topology, including its explicit pairs. This independently checks
Gumol's converted topology on these saved configurations. The coordinates
and previously generated Gumol forces came from the
[reconstruction result](PUBLISHED_POPC_RECONSTRUCTION_RESULT_20261111.md).

The [prospective protocol](published-popc-gromacs-force-protocol-v1.json)
used 1 nm unshifted Lennard-Jones and PME cutoffs, PME order 6, 1e-9 Ewald
tolerance, and reference Fourier spacings of 0.03 and 0.025 nm. GROMACS
dispersion correction was disabled for this force-only comparison; the
homogeneous correction adds no coordinate force. Energy comparisons were not
performed. The projected coordinate files were read back and checked against
the exact Amber coordinate inputs before running GROMACS.

| Published frame | Force components above limit | Maximum absolute difference | RMS difference |
| --- | ---: | ---: | ---: |
| 100 ns | 0 | 0.01400 kJ/mol/nm | 0.000684 kJ/mol/nm |
| 300 ns | 0 | 0.01431 kJ/mol/nm | 0.000695 kJ/mol/nm |
| 500 ns | 0 | 0.01401 kJ/mol/nm | 0.000699 kJ/mol/nm |

All 292,608 force components passed the predeclared limit of
0.01 kJ/mol/nm plus 1e-4 times the absolute reference component. The maximum
absolute difference can exceed 0.01 where its relative allowance applies.
All corresponding GROMACS mesh-convergence checks also passed.

The manifest SHA-256 is
99fc5fcf1cb4cf173f56cf4e8d313f0f9d190ba49f59fec58e6ede75f4418510.
All 111 recorded output files and all 19 pinned inputs matched their hashes.
The generated trajectory, projected frames, source snapshots and GROMACS
outputs remain outside Git in the ignored generated directory.

These are static forces on three related published POPC configurations after
constraint projection. They do not validate GPU execution, velocities,
pressure-coupled dynamics, membrane equilibration, WALP23 or Phase 2
acceptance. The source trajectory used different dynamics settings from the
Gumol pilot.
