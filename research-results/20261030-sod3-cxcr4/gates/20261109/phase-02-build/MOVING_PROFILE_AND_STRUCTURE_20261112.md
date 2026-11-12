# Moving POPC profile and membrane structure diagnostics

**Phase 2 remains open.** The [water investigation](MATCHED_WATER_ENSEMBLE_20261112.md)
was still in progress when this note was written. The results below are
bounded engineering diagnostics, not ensemble or physical acceptance.

## Moving-state timing

The [profile protocol](popc-moving-profile-v1.json) runs eight 1 fs
semi-isotropic pressure-coupled POPC steps on one CPU thread while the water
study shares the machine. It measures each complete MD propagation and
separately evaluates components at the resulting coordinates. To avoid the
earlier fixed-state cache artifact, it evaluates reciprocal forces at the
previous coordinates, restores the exact propagated coordinates and times a
fresh reciprocal calculation. It then measures the Coulomb call with that
reciprocal cache warm and the non-Coulomb call. These timings overlap and
are not additive. The profile itself adds substantial work and changes cache
history; it is not a production benchmark.

| Measurement | Median of eight steps, seconds |
| --- | ---: |
| MD propagation | 5.139 |
| Reciprocal forces after coordinate change | 0.496 |
| Full Coulomb forces after reciprocal calculation | 2.547 |
| Non-Coulomb forces | 1.713 |
| Constraint-history output | 0.020 |

The complete constraint history passed and the full force agreed with its
separately computed Coulomb and non-Coulomb components within the
predeclared tolerance. The manifest SHA-256 is
`7caa305ded6fd2ad054ecd298f06cac92afd8f078c51f56cbea9207cc78bc5ba`.
The relatively expensive Coulomb call motivates testing real-space work; it
does not by itself establish a validated optimization or achievable speedup.

An isolated candidate batches neighbor-list pair handling and defers
topological scale lookup until after the cutoff check. Its
[separate protocol](ewald-chunk-candidate-v1.json) requires POPC and WALP
pressure-control comparisons and a repeated moving-state profile. The
candidate lives under the ignored generated directory while the water study
pins the main source tree; its [reviewable patch](ewald-chunk-candidate-v1.patch)
is retained here. The candidate passed the 44 existing Ewald tests using both
the default and four-thread Rayon settings, and all 276 core library tests
with PME enabled and two Rayon threads. In the separately prescribed
eight-step POPC and WALP pressure controls, all proposal decisions and
constraint histories passed; maximum position differences from the original
were `7.83e-12` and `9.80e-12 nm`, respectively. The maximum initial force
differences were `7.39e-8` and `5.09e-8 kJ/mol/nm`.

The candidate's eight-step moving-profile median propagation time was 4.374 s
versus 5.139 s for the baseline (about 15% less time); the separately measured
Coulomb call after reciprocal evaluation was 1.961 s versus 2.547 s. These
are sequential runs under shared, changing system load, and medians do not
capture pressure-trial frequency. The result is a promising local observation,
not a validated long-run speedup. It requires broader engine tests, independent
ensemble and pressure validation, and a less contended target-hardware
benchmark before the change is promoted. The completed candidate manifest
SHA-256 is `f6730d05e6005e9a5783a44113a512a43004f64efd7d2f8d858cf0c9cc1e0807`;
all 15 recorded outputs matched their hashes.

The separate eight-proposal control processes took 191.2 s baseline versus
241.0 s candidate for POPC, and 175.5 s versus 232.5 s for WALP. Those
whole-process timings include setup, output and all eight pressure proposals,
and were collected at different times under different machine loads. They do
not demonstrate an end-to-end improvement; both these results and the faster
component-profile medians must remain visible until a controlled throughput
benchmark resolves the difference.

## Structure-observable workflow check

The [structure diagnostic](membrane-structure-diagnostic-v1.json) evaluates
the nine saved frames (initial plus eight steps) in each previously retained
POPC and WALP control. It computes projected box area per lipid,
phosphorus-plane separation, and one signed C–H bond-order measure at each
of six tail sites. Leaflet membership is set once from the first frame; no
phosphorus in these nine frames was closer to the opposite leaflet mean.

| System | Lipids | Initial area, nm²/lipid | Final area, nm²/lipid | Initial / final phosphorus separation, nm |
| --- | ---: | ---: | ---: | ---: |
| POPC | 128 | 0.615108 | 0.615098 | 3.814907 / 3.814958 |
| WALP/POPC | 114 | 0.678509 | 0.678498 | 3.787130 / 3.786762 |

The WALP box-area calculation includes the peptide footprint. The order
measures describe selected individual bonds, not full NMR order profiles.
The eight-femtosecond window cannot establish equilibration or even meaningful
stationarity, and the two systems are not independent replicates. The
diagnostic manifest SHA-256 is
`c4e61aee14e7e2a48df314ec7367df2b69f86e60f3ed23653813f24de891e022`.
The source and all frame/output hashes are retained with the generated result.

The reusable `scripts/phase2_membrane_structure_series.py` accepts a topology
and a JSON-lines series with `step`, `time_ps`, `temperature_k`,
`positions_nm` and orthorhombic `box_nm` on every line. It writes a hashed
CSV of temperature, volume and the same structural observables, and rejects
missing atoms, invalid bonds, duplicate or reversed times/steps. It explicitly
reports equilibration as not assessed. Nine-frame POPC and WALP series each
reproduced all shared values in the retained control diagnostic exactly. The format is
an analysis input, not a checkpoint or an exact restart.

Repeat into a fresh output directory using the existing reference environment:

```bash
dev_archive/generated/phase2-reference-env-20261110/bin/python scripts/phase2_membrane_structure_diagnostic.py --output /tmp/phase2-membrane-structure-repeat
```

Longer staged equilibration still needs a restart format that preserves the
integrator and barostat random state, a prospectively chosen observation
cadence and sampling/stationarity criteria, independent seeds, and actual
resource measurements. Published POPC frames are useful starts, not proof of
Gumol equilibration; a WALP-specific structural reference is also needed.
