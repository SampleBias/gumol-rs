# Native Gumol force and energy check on reference CXCR4

**Passed on 28 November 2026.** Gumol on the RTX PRO 6000 met the prespecified componentwise force and relative potential-energy tolerances on both frozen CXCR4 reference 41001 endpoints. The result supports measuring throughput on this configuration with the intended trajectory, checkpoint and restart cadence. Scientific pilot count remains zero. [Prespecified test](../../../../../docs/study-readiness/cxcr4-qualification-proposal-v1.md) · [Complete numerical results and job receipts](result.json)

| Thermostat setting of source run | CPU mesh components outside tolerance | Native components outside tolerance, read 1 / read 2 | Largest fraction of native component tolerance | RMS component error, kJ/mol/nm |
| --- | ---: | ---: | ---: | ---: |
| 310.15 K | 0 / 800,895 | 0 / 0 | 30.63% | 0.00036523 |
| 330 K | 0 / 800,895 | 0 / 0 | 27.11% | 0.00036524 |

Each native read evaluated 800,895 components. The two force arrays at each endpoint were byte-identical. The pair and Coulomb device-call counters each advanced from zero to one to two at each endpoint, with zero fallback calls and zero device errors. The CPU mesh check used at most 65.77% and 59.51% of its respective component tolerances. On the GPU, the closest components to their limits were x on sodium atom 266,703 and y on chloride atom 266,949, using one-based Amber indices. The largest absolute errors anywhere in the system were 0.0038954 and 0.0040031 kJ/mol/nm. [Raw counts, atom identities and per-read timings](result.json)

## Relative energies

The 310.15 K endpoint served as the common origin. Both reads passed all six matched potential-energy terms. Native energies came from the study engine's energy evaluator. The strict device counters apply to force calls. The largest normalized energy discrepancy was electrostatic, at 11.42% of its bound. The native additional global potential contributed zero at both endpoints.

| Potential term | Native change, kJ/mol | CPU reference change, kJ/mol | Absolute error, kJ/mol | Allowed error, kJ/mol |
| --- | ---: | ---: | ---: | ---: |
| Bonds | 1010.319107 | 1010.319107 | <0.000001 | 0.020103 |
| Angles | 3093.503223 | 3093.503223 | <0.000001 | 0.040935 |
| Torsions | 772.524948 | 772.524948 | <0.000001 | 0.017725 |
| Lennard-Jones pairs | 3437.888958 | 3437.888960 | 0.00000147 | 0.044379 |
| Dispersion tail | −1.892413 | −1.892424 | 0.00001062 | 0.010019 |
| Electrostatics | 8137.253472 | 8137.263909 | 0.010437 | 0.091373 |

## Measurements and reproduction

- Both two-segment backups verified against their prior terminal records. The reader recovered step-32 positions and orthorhombic cells from their stored 64-bit values. Gumol restored its phase space against the same topology and settings and checked a hash of every Cartesian position against the CPU input. Both geometry checks ran locally before GPU submission and again on the device host. These are engineering checkpoints after 0.032 ps. Their thermostat settings label the arms. [Source checkpoints and actual terminal temperatures](../../20261126/phase-07-qualification/cxcr4-rtx-ordered-restart.json)
- The CPU calculation used OpenMM Reference 8.6.1.dev-b399af4, double precision, a 1 nm cutoff, Ewald alpha 4.5/nm and the prescribed 768 × 810 × 1024 and 800 × 840 × 1050 meshes. Direct terms and reciprocal PME were evaluated separately. On a 64³ calibration mesh at each endpoint, summing the pieces reproduced the complete Amber force array to within 1.5 × 10⁻¹¹ kJ/mol/nm and the total energy to within 2.9 × 10⁻⁷ kJ/mol. A charge-zero evaluation retained the Amber Lennard-Jones parameters, including the exceptions, and evaluated the dispersion correction both on and off. [CPU evaluation](endpoint_reference.py) · [Energy decomposition](lj_reference.py) · [Compared energy terms](result.json)
- The native worker used repository base `b6d5c3675707fafe3ab4c769eb8a70e4b16bfc56`, the locked release build, `pme` and `gpu-coulomb-neighbors`, four Rayon threads, a 10 Å cutoff, order-six PME, 0.5 Å spacing, dispersion correction on and unshifted Lennard-Jones energy. Its executable SHA-256 was `a7feecfb17a7aaddabfc26d872c02d327cba8855bb0c671ccea66364349357c0`. GPU model, driver (620.70.06), CUDA model (compute capability 12.0), runtime library identities, checkpoint hashes and raw term energies are recorded with the measurements. [Native worker](../../../../../examples/study_endpoint_forces.rs) · [Result and runtime identities](result.json)
- The private Hugging Face bucket `S4MPL3BI4S/gumol-phase7-20261125` holds `input.tar.gz` and `output.tar.gz` under each job's `bucket_prefix` in the result. The CPU output contains coarse and fine NumPy force arrays, energy records and convergence reports. The GPU output contains little-endian float64 force arrays in Amber atom order, per-read counters and energies. Both returned archive hashes matched the worker logs, and local comparison covered all four force reads. [Comparison code](compare_endpoints.py) · [CPU job](https://huggingface.co/jobs/S4MPL3BI4S/6b0ad7bc6c5d61fff18cc51d) · [GPU job](https://huggingface.co/jobs/S4MPL3BI4S/6b0ad9c06c5d61fff18ccaf0)

The local evidence directory for this run is `/home/s4mpl3bi4s/.cache/rust-tmp/gumol-native-cxcr4.yu4GkLuN`. Reproduce the recorded comparison into a new file using the study Python environment and the original reference topology. This rereads both returned force datasets and checks their hashes.

```sh
gate=research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4
work=/home/s4mpl3bi4s/.cache/rust-tmp/gumol-native-cxcr4.yu4GkLuN
top=/home/s4mpl3bi4s/.cache/rust-tmp/gumol-model-qualification.EJdoJurU/rtx-rerun-return/physiologic-restored/segment-2/system.prmtop
python=/home/s4mpl3bi4s/.cache/rust-tmp/gumol-study-venv/bin/python
if test ! -f "$work/lj-energy.json"; then
    "$python" -B "$gate/lj_reference.py" "$top" "$work" "$work/lj-energy.json"
fi
"$python" -B "$gate/compare_endpoints.py" "$work" "$top" "$work/replay.json"
cmp "$gate/result.json" "$work/replay.json"
```

**Estimated cloud compute was $0.094 against the approved $1.44 ceiling.** One CPU Upgrade job and one RTX PRO 6000 job completed. Rounding each provider interval from creation through completion up to whole minutes gives four CPU minutes at $0.03/hour and two GPU minutes at $2.75/hour. The estimate includes startup time. The final invoice was unavailable. The existing private bucket had sufficient included storage for both transfers. [Provider billing and rates](https://huggingface.co/docs/hub/en/jobs-pricing)

A representative throughput and fresh-process restart measurement is the next decision for reference CXCR4. Static force timings cannot establish ns/day or a production budget. This result covers the reference construct and these two states. CXCR4 E343K model qualification, SOD3 hydrated zinc qualification, membrane equilibration and scientific pilot release remain open.
