# Study-model qualification measurements, 27 November 2026

**Both model releases are on hold.** This work measured an alternate CXCR4 backend and checked the SOD3 embedding inputs for the proposed oxidized-state calculation. No scientific pilot or complete 4 ns membrane window was acquired. The previously frozen settings and force tolerances govern the comparisons below. [Frozen criteria and previous engineering results](../../20261126/phase-07-qualification/MODEL_QUALIFICATION.md)

## CXCR4 backend benchmark

The user approved one RTX PRO 6000 benchmark up to $2.75. The job used the earlier checksum-pinned reference 41001 Amber inputs from a read-only bucket, one attempt and a 40-minute timeout. Its running interval was 60.205 s. Rounding up to two minutes at the recorded rate gives an estimated $0.092. The final invoice is unverified. [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b09c48a54072e8b716a3b7f) · [Hardware price and billing](https://huggingface.co/docs/hub/en/jobs-pricing) · [Returned measurements, inputs and cost](openmm-cuda-benchmark.json)

The OpenMM 8.6.1 CUDA run used mixed precision with GPU PME, deterministic forces, 1 fs steps, 1 bar, zero surface tension and a membrane pressure proposal every four steps. OpenMM's Langevin middle integrator used 10/ps friction; Gumol uses velocity Verlet and CSVR. The two barostats and random streams also differ. OpenMM's Amber import initially yielded 171,503 constraints. Adding the 63,648 three-site water H–H distances from their equilibrium bonds and angles reproduced Gumol's count of 235,151 constraints on 266,965 atoms. All rates include synchronization and energy readback at each timed endpoint. Each arm used 100 warm-up steps and three blocks of 200 steps. [Executed worker](openmm_cuda_benchmark.py)

| Temperature | Timed block durations (s) | Median rate (ns/day) | Projected loop hours for 8 ns |
| --- | --- | ---: | ---: |
| 310.15 K | 0.927, 0.925, 0.953 | 18.65 | 10.30 |
| 330 K | 0.924, 0.884, 0.849 | 19.56 | 9.82 |

Both contexts restored their step-700 checkpoint on the same device, recovered the step, clock, box and energies within the worker's checks, and advanced to step 704. Each arm reached 0.704 ps. The two 8 ns projections sum to 20.11 GPU-hours or $55.31 at $2.75/hour for one start. This extrapolates the timed mesh only and excludes preparation, trajectory output, backup, analysis and retries. By comparison, extrapolating the two archived 32-step Gumol loops gives 50,461 GPU-hours for the same step counts; neither short observation establishes a sustained rate. [Prior Gumol timings](../../20261126/phase-07-qualification/cxcr4-rtx-ordered-restart.json)

### Saved-frame force comparison

The local comparison used the archived pre-heating frame, the independently retained 800 × 840 × 1050 reference force array and the existing per-component tolerances. Changing only the reciprocal mesh isolates its effect in double-precision OpenMM Reference. The full-system check reconstructs the benchmark force field and constraints and evaluates it at the exact archived force-reference positions. The maximum coordinate difference between that snapshot and the original Amber file was 9.59 × 10⁻⁹ nm. Both mesh checks use an Ewald splitting coefficient of 4.5/nm. [Static force results](openmm-mesh-checks.json) · [Replay checker](check_timed_mesh.py)

| Mesh and comparison | Components outside application tolerance / 800,895 | Components outside stricter reference-convergence tolerance | Largest application error / limit |
| --- | ---: | ---: | ---: |
| Timed 270 × 270 × 360, mesh only | 8,418 | 177,348 | 6.068 |
| Candidate 512 × 540 × 672, mesh only | 0 | 2,451 | 0.332 |
| Candidate 512 × 540 × 672, complete force | 0 | 2,451 | 0.332 |

### Finer mesh on CUDA

**The 512 × 540 × 672 CUDA configuration failed the saved-frame force gate.** One RTX PRO 6000 job used the same pinned Amber inputs, the exact saved positions and box, and the same 4.5/nm Ewald splitting coefficient. Each downloaded force array matched its checksum from the device run. Local comparison used the archived 800 × 840 × 1050 OpenMM Reference array as the denominator for both tolerances. Replaying the CPU Reference calculation on the finer candidate reproduced its earlier worst error and both failure counts exactly. [Executed worker](finer_cuda_check.py) · [Force comparison](recount_finer_forces.py) · [Job, force-array hashes and measurements](finer-cuda-result.json)

| Platform and precision on the candidate mesh | Components outside application tolerance / 800,895 | Atoms with an application failure / 266,965 | Components outside reference-convergence tolerance / 800,895 |
| --- | ---: | ---: | ---: |
| OpenMM Reference, double | 0 | 0 | 2,451 |
| CUDA, mixed | 409,842 | 196,863 | 746,464 |
| CUDA, double, static control | 800,895 | 266,965 | 800,895 |

The largest mixed-precision error relative to its application limit was 76.21 times the limit, on the z component of atom 2,135 (one-based). The double-precision array was finite, but 800,608 component magnitudes were within 4,096 of 2³¹ kJ/mol/nm. The archived reference peaked at 2,568.34 kJ/mol/nm.

| Temperature | Mixed-precision 200-step block durations (s) | Median rate (ns/day) |
| --- | --- | ---: |
| 310.15 K | 4.084, 4.101, 4.107 | 4.21 |
| 330 K | 4.078, 4.053, 4.015 | 4.26 |

Both mixed-precision arms restored step 700 in the same context and advanced to step 704 (0.704 ps). These measurements supply zero complete 4 ns membrane windows. Study use still requires force agreement, pressure verification, cross-process recovery, a prospective backend decision and assessment of the frozen membrane windows. The job used one attempt and a 20-minute timeout under the approved $1 ceiling. Its 95.226 s running interval rounds up to two minutes and an estimated $0.092 at the provider rate. The invoice is unverified. [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b09cf3654072e8b716a56e2) · [Provider billing](https://huggingface.co/docs/hub/en/jobs-pricing) · [Change control](../../../../../docs/study-readiness/phase-01-change-control-v0.2.md)

### Local CPU force breakdown

OpenMM Reference evaluated bonds, angles, periodic torsions, direct-space nonbonded forces and reciprocal PME separately on the same saved coordinates at 512 × 540 × 672. Summing the five arrays reproduced the archived same-mesh total to within 3.87 × 10⁻¹² kJ/mol/nm across all 800,895 components. Bonded plus direct-space forces also reproduced the separately archived nonreciprocal array to within 3.96 × 10⁻¹² kJ/mol/nm. Against the 800 × 840 × 1050 reference, zero summed components exceeded the application tolerance and 2,451 exceeded the tighter convergence tolerance. [Measurements and array checksums](cxcr4-force-breakdown.json) · [Local replay](cxcr4_force_breakdown.py)

| CPU force contribution | RMS component (kJ/mol/nm) | Largest absolute component (kJ/mol/nm) |
| --- | ---: | ---: |
| Bonded (bonds, angles and torsions summed) | 59.85 | 2,081.13 |
| Direct-space nonbonded | 575.02 | 2,362.60 |
| Reciprocal PME | 45.70 | 736.60 |
| Total | 573.10 | 2,568.34 |

A second static CPU check rebuilt the Amber system with flexible bonded terms and omitted constraints at the fixed coordinates. It removed the nonbonded force, then torsions, then angles, querying the total in a fresh context each time. The maximum differences from the corresponding group sums were 6.82 × 10⁻¹³ kJ/mol/nm for all bonded terms, 4.55 × 10⁻¹³ for bonds plus angles, and zero for bonds alone.

After subtracting CPU bonded and direct-space forces from the saved CUDA double total, 800,608 components fell within 0.01 kJ/mol/nm of either +2³¹ or −2³¹. Subtracting the **complete** CPU force gave 1,465 components in that band. This motivated the on-device force isolation below.

The worst mixed-precision component by application tolerance was atom 2,135 along z. CPU bonded, direct and reciprocal contributions were −114.577, +189.016 and −74.301 kJ/mol/nm. They summed to +0.139 kJ/mol/nm on the candidate mesh, while the saved CUDA total was −0.624 kJ/mol/nm. The CUDA record contains only the total, so its mixed-precision error cannot yet be assigned to a group.

To replay locally, point `saved_run` to the directory with the two downloaded CUDA arrays (`cuda-mixed.npy`, `cuda-double.npy`) and the saved CPU array (`preflight/reference-double.npy`). Use the original Phase 7 force archive and pinned Amber model. The command writes the five full arrays to `groups.npz`, the sum to `reassembled.npy`, and the checksums and comparison to `force-breakdown.json` under a new output directory.

```sh
python -B cxcr4_force_breakdown.py "$cxcr4" "$force_archive" "$saved_run" "$scratch/force-breakdown"
```

### Double-precision CUDA force isolation

On reference 41001 at the same saved coordinates and 512 × 540 × 672 mesh, the first reciprocal-only and nonreciprocal GPU force reads both agreed with their stored CPU groups. Requesting all forces together reproduced the previous anomalous CUDA array exactly. The table compares each read with its own same-mesh CPU counterpart over 800,895 components. The diagnostic bound was 0.01 kJ/mol/nm plus 0.0001 times the absolute CPU component. [Verified measurements and force-array checksums](cuda-reciprocal-split-result.json) · [Executed worker](cuda_reciprocal_split.py) · [Comparison](compare_reciprocal_split.py)

| Force request | Components outside bound | Largest absolute difference (kJ/mol/nm) |
| --- | ---: | ---: |
| Reciprocal PME alone, first read in fresh split context | 0 | 0.0001483 |
| All forces except reciprocal PME | 0 | 0.004128 |
| All forces together, split groups | 800,895 | 2.1474842 × 10⁹ |
| All forces together, original group assignments in a separate context | 800,895 | 2.1474842 × 10⁹ |

Adding the two first isolated reads locally passed the application tolerance against the archived 800 × 840 × 1050 reference on every component (largest difference 0.005271 kJ/mol/nm). The tighter reference-convergence bound was exceeded on 32,270 components. The ordinary sum of those two arrays differed from the on-device combined read by more than 0.01 kJ/mol/nm on every component. Removing the nearest integer multiple of 2³² from that difference still left every component outside the same absolute band.

In the split context the request order was reciprocal only, nonreciprocal only, all groups, an empty group, nonreciprocal only, then reciprocal only. The empty group returned zero and the nonreciprocal repeat matched exactly. The reciprocal repeat differed from its first read by up to 2,147,484,384.60 kJ/mol/nm with identical coordinates and settings. Both repeats matched exactly in the CPU preflight. The worker saved the four original force arrays and the maximum repeat differences. These observations establish a failure of the combined CUDA request and a history-dependent reciprocal read. The fresh-context experiment below isolates the shortest observed failing sequence and retains every repeated array. This configuration remains ineligible for study runs.

The single RTX PRO 6000 job ran for 44.405 seconds with a 15-minute timeout and zero retries. Its running interval rounds up to one minute at the API rate, an estimated $0.046 against the approved $0.75 compute ceiling. The invoice is unverified. [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b09d75554072e8b716a6ad2) · [Provider billing](https://huggingface.co/docs/hub/en/jobs-pricing)

The local comparison accepts downloaded force arrays and the worker's `split.json`. To replay the preflight, substitute `Reference` for `CUDA` in the measurement command. Both platforms use the original Amber inputs and exact saved positions.

```sh
python -B cuda_reciprocal_split.py "$cxcr4" "$force_archive/frame.npz" "$scratch/split" --platform CUDA
python -B compare_reciprocal_split.py "$scratch/split" "$scratch/force-breakdown/groups.npz" "$saved_run"
```

### Consecutive CUDA reciprocal reads

**Two consecutive reciprocal-only force requests reproduce the failure.** Seven double-precision RTX PRO 6000 cases used the same fixed frame, PME mesh, engine build and device settings. Each case started a new process, read the ungrouped total in its own context as in the prior job, then created a fresh context with reciprocal PME in group 1. All seven first reciprocal reads matched the saved first CUDA reciprocal array exactly and passed the same-mesh CPU comparison on all 800,895 components. The CPU preflight replayed the full original sequence and reproduced every archived CPU control exactly. [Per-read comparisons, sequences and checksums](cuda-read-order-result.json) · [Worker](reciprocal_read_order.py) · [Local comparison](compare_read_order.py)

| Requests in the fresh split context | Components outside tolerance on the first reciprocal read | Components outside tolerance on the next reciprocal read |
| --- | ---: | ---: |
| Reciprocal, reciprocal | 0 | 800,895 |
| Reciprocal, nonreciprocal, reciprocal | 0 | 800,895 |
| Reciprocal, empty group, reciprocal | 0 | 800,895 |
| Reciprocal, all groups, reciprocal | 0 | 800,895 |

The consecutive-read case included a third reciprocal read, which also failed on every component. The second consecutive reciprocal array was byte-identical to the reciprocal result after a single intervening empty or nonreciprocal request. The two longer prefixes and the full historical sequence also ended with every component outside tolerance. All original ungrouped totals reproduced the prior anomalous total byte for byte. All 34 GPU readbacks are retained by checksum in the private job archive, which holds eight distinct force arrays.

At the recorded OpenMM revision, the common PME code allocates two grids with two double values per point and registers one for automatic clearing. At 512 × 540 × 672, each grid contains 185,794,560 points and occupies **2,972,712,960 bytes**. The CUDA buffer-clearing interface takes the byte size in a signed 32-bit integer before converting it to a count of four-byte words. Its maximum byte count is 2,147,483,647. The required 743,178,240 words fit after division. This size mismatch is a concrete candidate for the repeat-read failure. A causal test would correct the byte-count handling end to end in an isolated OpenMM build, then repeat the consecutive and combined requests against these saved arrays. The current CUDA configuration remains ineligible for study runs. [Pinned PME allocation](https://github.com/openmm/openmm/blob/b399af4725573963b46d6c1083fdcf7a37615857/platforms/common/src/CommonCalcNonbondedForce.cpp#L415-L427) · [Pinned CUDA buffer clearing](https://github.com/openmm/openmm/blob/b399af4725573963b46d6c1083fdcf7a37615857/platforms/cuda/src/CudaContext.cpp#L690-L747)

One job ran for 105.398 seconds with a 15-minute timeout and zero retries. Rounding its running interval up to two minutes at the returned rate gives an estimated $0.092 against the approved $0.75 ceiling. The invoice is unverified. [Provider job](https://huggingface.co/jobs/S4MPL3BI4S/6b09d9fd54072e8b716a6e6f) · [Provider billing](https://huggingface.co/docs/hub/en/jobs-pricing)

To replay the GPU cases, use a fresh output directory. For the local CPU preflight, run the `prior_order` case with `--platform Reference`. The comparison takes the CPU output directory from the preceding split-force experiment.

```sh
for case_name in repeat nonreciprocal combined empty prefix_total prefix_empty prior_order; do
  python -B reciprocal_read_order.py "$cxcr4" "$force_archive/frame.npz" "$scratch/order" --platform CUDA --case "$case_name" || exit 1
done
python -B compare_read_order.py "$scratch/order" "$prior_cpu_split" --platform CUDA
```

## SOD3 oxidized site

The two existing fields were selected using the dry reduced site. Rebuilding them from the pinned Amber parents reproduced the archived atom indices, residue indices, rejected residues, positions and charges exactly. Placing each archived field around the previously selected 104-atom oxidized wet geometry put an external atom of Amber residue 161 inside the exclusion boundary near His98 HD1. Applying the same 12 Å zinc-centered shell and 2.5 Å whole-residue exclusion to the oxidized geometry produced the following field sizes and minimum atom-to-charge distances. [Reconstruction and per-residue changes](sod3-oxidized-fields.json) · [Field checker](oxidized_field.py)

| Parent charge environment | Original atoms / nearest distance | Reselected atoms / nearest distance |
| --- | ---: | ---: |
| Reference | 400 / 1.705 Å | 404 / 2.520 Å |
| N180A/R186A control | 415 / 1.698 Å | 419 / 2.524 Å |

Both calculations use the same archived quantum geometry with different classical environments. The point charges still originate in reduced-parent packages. The proposed oxidized doublet, bridge protonation and water population remain scientific assumptions. The 2JLP deposition supplies experimental geometry. The proposed reference still requires state evidence, numerical uncertainty, Cartesian forces on both metals and transfer to held-out geometries. [Crystal structure](https://www.rcsb.org/structure/2JLP) · [Prospective zinc reference](../../20261126/phase-07-qualification/ZINC_REFERENCE_PROPOSAL.md)

The 404-charge reference field was used in two local PySCF 2.15.1 density-fitted unrestricted Hartree–Fock trials on the full 104-atom geometry. The def2-SVP trial used 20.7 GB of scratch and reached its 600 s limit before recording an SCF cycle. A minimal STO-3G trial completed 29 cycles in 720 s. At its last checkpoint the orbital-gradient norm was 0.00694 hartree against the requested 0.00001. Its spin expectation was 0.778 for a target doublet of 0.75. The checkpoint therefore supplies an unconverged starting guess. Both trials used def2-universal-jkfit auxiliary functions. Orbital stability, qualifying correlated forces, reference uncertainty and held-out transfer remain open. [Measured time limits, checkpoint and gradient](sod3-scf-feasibility.json) · [Electronic calculation](oxidized_scf.py)

## Reproduction

Use the Phase 3 Amber packages, the Phase 7 pre-heating force archive and Python environments with the recorded OpenMM, NumPy and PySCF versions. Create fields in a new directory. The Amber preflight runs locally. The CUDA timing path additionally requires the RTX device, OpenMM CUDA plugin and the original pinned Amber inputs. [OpenMM installation](https://docs.openmm.org/latest/userguide/application/01_getting_started.html)

```sh
python -B oxidized_field.py "$panel" "$scratch/fields" > "$scratch/fields.json"
python -B openmm_cuda_benchmark.py "$cxcr4" --prepare-only
python -B check_timed_mesh.py "$force_archive" --mesh timed
python -B check_timed_mesh.py "$force_archive" --mesh candidate
python -B check_timed_mesh.py "$force_archive" --mesh candidate --model "$cxcr4"
python -B finer_cuda_check.py "$cxcr4" "$force_archive/frame.npz" "$scratch/finer-reference" --reference-only
python -B finer_cuda_check.py "$cxcr4" "$force_archive/frame.npz" "$scratch/finer-cuda"
python -B recount_finer_forces.py "$force_archive/refined.npy" "$scratch/finer-cuda/cuda-mixed.npy"
python -B recount_finer_forces.py "$force_archive/refined.npy" "$scratch/finer-cuda/cuda-double.npy"
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=2 timeout 600 python -B oxidized_scf.py \
  "$scratch/fields/reference-oxidized-field.npz" "$scratch/fields.json" "$scratch/svp.chk" --basis def2-svp --cycles 12
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 timeout 720 python -B oxidized_scf.py \
  "$scratch/fields/reference-oxidized-field.npz" "$scratch/fields.json" "$scratch/sto3g.chk" --basis sto-3g --cycles 45
```

The bounded SCF commands exited 124 on the local i7-6700 host. Direct PySCF temporary files to disk using `TMPDIR` and `PYSCF_TMPDIR`. To audit a saved determinant, load its MO coefficients and occupations with `scf.chkfile.load_scf`, reconstruct the embedded density-fitted UHF solver with the same field and basis, and form the density, Fock matrix and orbital gradient with `make_rdm1`, `get_fock` and `get_grad`. Evaluate `uhf.spin_square` with the occupied orbitals and AO overlap. Resource limits identify the trials; the cycle reached depends on the machine and its load.
