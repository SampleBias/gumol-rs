# Published POPC frame reconstruction and force comparison

Three configurations at 100, 300 and 500 ns were extracted from the
[checksum-verified published Lipid21 POPC trajectory](https://zenodo.org/records/14776136).
The source trajectory and extracted files remain unchanged. As recorded in the
[trajectory inventory](OPENMM_POPC_LOCAL_BENCHMARK_20261111.md), the compressed
source coordinates do not meet the native constraint screen as stored.

The [reconstruction protocol](published-popc-frame-reconstruction-protocol-v1.json)
unwrapped bonded molecules using minimum images and applied OpenMM Reference
mass-weighted projection to the original 25,856 native distance targets.
Separate reconstructed geometry and Amber coordinate files were written for
each frame. All three passed the predeclared displacement and geometry limits.

| Source time | RMS atom movement | Largest atom movement | Largest serialized constraint error |
| --- | ---: | ---: | ---: |
| 100 ns | 0.000342 nm | 0.001320 nm | 1.38e-7 |
| 300 ns | 0.000340 nm | 0.001306 nm | 1.40e-7 |
| 500 ns | 0.000339 nm | 0.001373 nm | 1.40e-7 |

Movement is measured using minimum-image displacement relative to each
compressed input. The original allowed bounds were 0.001 nm RMS, 0.005 nm
maximum movement and 1e-4 relative constraint error. The serialized coordinates
were read back and checked, with maximum component serialization error 5.1e-9
nm. The reconstruction manifest SHA-256 is
bb7680499a359718af752c58d8760cf89b027c7c747c4fcca65fc1ddd64361af.

The separately specified [force protocol](published-popc-force-comparison-protocol-v1.json)
compared Gumol CPU/PME forces with OpenMM Reference at two meshes. All
292,608 native force components across the three frames passed the
predeclared absolute-plus-relative limits, and all reference-mesh convergence
screens passed.

| Source time | Maximum force-component difference | RMS force-component difference |
| --- | ---: | ---: |
| 100 ns | 0.00363 kJ/mol/nm | 0.000302 kJ/mol/nm |
| 300 ns | 0.00350 kJ/mol/nm | 0.000296 kJ/mol/nm |
| 500 ns | 0.00315 kJ/mol/nm | 0.000301 kJ/mol/nm |

The comparison manifest SHA-256 is
61985a4e4d2185a1e37388d0e3b50dbe6d7f53a81cf17c29462ddfdc87e4408f.
All six reconstruction outputs and 33 comparison outputs matched their
recorded hashes, and recorded input hashes matched after the runs.

OpenMM independently evaluates the forces but uses the same converted Amber
topology as Gumol. This does not independently validate topology conversion,
GPU execution, velocities, pressure-coupled dynamics, structural
equilibration, WALP23 or Phase 2 acceptance. The coordinates were altered to
satisfy constraints; they are not an exact recovery of the uncompressed
trajectory or restart states. The original failed compressed-frame geometry
checks remain recorded.
