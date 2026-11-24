# CXCR4 panel fixed-cell preparation · 24 November 2026

All eight models passed the fixed-cell CPU readback, the Gumol–OpenMM fine-grid checks and a four-step native CPU startup. The local preparation uses the eight original full-size hydrated membrane packages. Each endpoint has to pass the force, contact and serialized constraint checks on its own coordinates. [Original panel and input hashes](membranes/panel-readback.json) · [Preparation limits](../../20261109/phase-02-build/membrane-preparation-protocol-v1.json)

| Model and seed | Projected component RMS | Maximum atom force | Maximum residue RMS | Maximum relative constraint error | Heavy pairs below 2 Å | Native CPU steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Reference 41001](membranes/conditioned/CXCR4_reference-41001/cpu-readback.json) | 1.254 | 66.876 | 23.341 | 1.19 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_reference-41001/cpu-startup.json) |
| [Reference 41002](membranes/conditioned/CXCR4_reference-41002/cpu-readback.json) | 1.517 | 67.192 | 23.113 | 1.24 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_reference-41002/cpu-startup.json) |
| [R334X 41001](membranes/conditioned/CXCR4_R334X-41001/cpu-readback.json) | 1.862 | 98.923 | 24.739 | 1.23 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_R334X-41001/cpu-startup.json) |
| [R334X 41002](membranes/conditioned/CXCR4_R334X-41002/cpu-readback.json) | 1.466 | 69.049 | 23.423 | 1.19 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_R334X-41002/cpu-startup.json) |
| [E343K 41001](membranes/conditioned/CXCR4_E343K-41001/cpu-readback.json) | 1.763 | 85.906 | 24.515 | 1.22 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_E343K-41001/cpu-startup.json) |
| [E343K 41002](membranes/conditioned/CXCR4_E343K-41002/cpu-readback.json) | 1.672 | 94.027 | 23.499 | 1.17 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_E343K-41002/cpu-startup.json) |
| [E343D 41001](membranes/conditioned/CXCR4_E343D-41001/cpu-readback.json) | 1.437 | 98.728 | 23.684 | 1.34 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_E343D-41001/cpu-startup.json) |
| [E343D 41002](membranes/conditioned/CXCR4_E343D-41002/cpu-readback.json) | 1.610 | 69.350 | 24.404 | 1.41 × 10⁻⁷ | 0 | [4](membranes/conditioned/CXCR4_E343D-41002/cpu-startup.json) |
| Limit | 10 | 100 | 25 | 10⁻⁴ | 0 | 4 required |

Across the eight saved endpoints, the largest absolute Gumol–OpenMM energy difference at the startup mesh was 0.00000978 kJ/mol per atom (limit 0.01). The largest force-component RMS difference was 0.00618 kJ/mol/nm (limit 2). All 32 Phase 4 regression tests passed, including replay of the archived four-step records for every seed. Run `python -B -m unittest discover -v` from this directory in the preparation environment to repeat the suite. [Archive and startup tests](test_membrane_archives.py)

The three force columns use kJ/mol/nm. For reference 41002 the initial unrestrained minimization ended at an atom peak of 582.81. Protein damping and rigid-water adjustment lowered the residue peak below 25 while one atom remained above 125. A rejected water adjustment at stage 17 reproduced the stage-16 checkpoint byte for byte. The two mixed-precision energies differed by 0.000353 kJ/mol. The preparation program now restores the exact input coordinates after a rejected move and measures that single geometry once for the descent check. Starting from stage 16, 100 whole-system damped steps on CPU and a subsequent rigid-water adjustment produced the archived stage-18 endpoint. [Retained preparation history](membranes/conditioned/CXCR4_reference-41002/conditioning.json) · [Saved coordinates](membranes/conditioned/CXCR4_reference-41002/conditioned.inpcrd.xz)

Gumol and OpenMM agreed on reference 41002 to 0.00000935 kJ/mol per atom in energy and 0.00613 kJ/mol/nm in force-component RMS at the startup mesh. Four native CPU steps completed at 1 fs with a 50 K target. All 235,151 constraints were monitored each step. The maximum relative error was below 1.0 × 10⁻¹⁰ and the fixed cell retained its initial volume of 2,879,719.896 Å³. [Fine-grid comparison](membranes/conditioned/CXCR4_reference-41002/fine-point.json) · [CPU startup](membranes/conditioned/CXCR4_reference-41002/cpu-startup.json) · [Raw records](membranes/conditioned/CXCR4_reference-41002/startup-records.tar.xz) · [Rejected water adjustment](membranes/conditioned/CXCR4_reference-41002/rejected-water.json)

## Coupled correction on R334X

At stage 10 of R334X 41001, two POPC phosphate oxygens exceeded the atom limit. A sodium ion, a chloride ion and one water exceeded the residue limit. The follow-up adjusted 15 atoms outside the constraint graph and 39 rigid waters together. Each water moved by translation and rotation. The solver used local force responses to propose coordinates and evaluated each trial in the complete, original potential. The selected trial lowered the energy. CPU measurements on the separately serialized starting and ending geometries also gave a decrease of 0.105 kJ/mol. The final force screen covers all 266,712 atoms. [Starting coordinates](membranes/conditioned/CXCR4_R334X-41001/stage-10.inpcrd.xz) · [Starting CPU measurement](membranes/conditioned/CXCR4_R334X-41001/stage-10-cpu-readback.json) · [Solver and retained stages](membranes/conditioned/CXCR4_R334X-41001/conditioning.json) · [Correction program](hydrated_atoms.py)

At the finer mesh, the maximum atom and residue forces were 98.958 and 24.730 kJ/mol/nm in Gumol and 98.950 and 24.730 in OpenMM. Gumol completed four CPU steps with 235,033 constraints monitored per step. [Fine-grid comparison](membranes/conditioned/CXCR4_R334X-41001/fine-point.json) · [Startup and raw-data hashes](membranes/conditioned/CXCR4_R334X-41001/cpu-startup.json)

To replay the correction itself, restore the R334X 41001 package and saved history using the commands below. Decompress its archived `stage-10.inpcrd.xz` to `$work/saved/stage-10.inpcrd`, then run `condition_membrane.py "$work/$label" "$work/correction" --resume "$work/saved" --resume-stage 10 --relax-hydrated-atoms --platform CPU`. The solver records the mobile atom indices, intact waters, trial energies and force scores. The original stage-11 receipt inherited the water schedule’s iteration label of 80. The coupled solver used an SLSQP cap of 100. The replay records that cap explicitly.

## Preparation stages for the additional starts

The table lists the final stage selected from each operation. Begin with the baseline schedule in `condition_membrane.py`, then supply the indicated option, the prior output directory with `--resume`, and its selected stage with `--resume-stage`. Each operation writes to a fresh output directory. The platform stays the same until the next CPU or CUDA label. Each water or coupled correction runs for at most eight stages per invocation. CPU readback follows the final correction in every case. [Conditioning program](condition_membrane.py) · [Original reference history](REFERENCE_STARTUP.md)

| Model and seed | Selected operations and final stages |
| --- | --- |
| Reference 41002 | CUDA baseline 5, `--refine` 6, `--damp-solute` 10, `--relax-water` 16. CPU `--damp` 17, `--relax-water` 18. |
| R334X 41001 | CUDA baseline 5, `--refine` 6, `--damp-solute` 7, `--relax-water` 8, `--damp` 9, `--relax-water` 10. CPU `--relax-hydrated-atoms` 11. |
| R334X 41002 | CUDA baseline 5, `--refine` 6, `--damp-solute` 7, `--relax-water` 15, `--damp` 16, `--relax-water` 18. |
| E343D 41001 | CUDA baseline 5, `--refine` 6, `--damp-solute` 10, `--relax-water` 13, `--damp` 14, `--relax-water` 17. |
| E343D 41002 | CUDA baseline 5, `--refine` 6, `--damp-solute` 8, `--relax-water` 9. |
| E343K 41001 | CPU baseline 1. CUDA baseline 5, `--refine` 6, `--damp` 9, `--relax-hydrated-atoms` 17, 25 and 33, `--relax-water-batches` 35. |
| E343K 41002 | CPU baseline 1. CUDA baseline 5, `--refine` 6, `--damp` 10, `--relax-hydrated-atoms` 18, 26 and 34. CPU `--relax-water-batches` 35, `--relax-hydrated-atoms` 36. |

For E343K 41001 the remaining force peaks were in dispersed waters. The final two corrections fit local groups of rigid waters, with each selected move lowering both the full-system energy and the sum of squared water force excesses. Each saved endpoint was screened across the whole model. [Rigid-water corrections](hydration_relaxation.py)

For E343K 41002 the stage-34 atom and residue peaks were 100.98 and 25.25 kJ/mol/nm. A separate solute-damping trial reached its 900-second limit with an excessive residue force. In the retained run, adjustment of 78 waters left Giα Asp337 OD1 and a chloride ion above their respective limits. A coupled CPU adjustment of six unconstrained atoms and seven rigid waters lowered the full-system energy by 0.021 kJ/mol and brought both peaks below their limits. [Retained stages](membranes/conditioned/CXCR4_E343K-41002/conditioning.json) · [Fine-grid comparison](membranes/conditioned/CXCR4_E343K-41002/fine-point.json)

## Replay a saved endpoint

Run from this directory in the pinned [preparation environment](MEMBRANE_PREPARATION.md). Select the construct and seed, then unpack its original topology and restore the numbered restart expected by the conditioning program.

```sh
construct=reference
label=CXCR4_reference-41002
records=$PWD/membranes/conditioned/$label
work=$(mktemp -d)
export OPENMM_CPU_THREADS=2 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=2
tar -xJf "membranes/$construct.tar.xz" -C "$work"
mkdir "$work/saved"
cp "$records/conditioning.json" "$work/saved/"
stage=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["stages"][-1]["stage"])' "$records/conditioning.json")
xz -dc "$records/conditioned.inpcrd.xz" > "$work/saved/stage-$stage.inpcrd"
python -B condition_membrane.py "$work/$label" "$work/readback" --resume "$work/saved" --measure
```

To replay the fine-grid comparison and native startup, continue in the same shell with the release PME build. The audit uses the new measurements and checks both the original coordinates for the selected seed and the saved coordinates supplied to Gumol. [Release build instructions](MEMBRANE_PREPARATION.md)

```sh
repo=$(git rev-parse --show-toplevel)
bin_dir=${CARGO_TARGET_DIR:-$repo/target}/release
run=$work/startup
mkdir "$run"
cp membranes/reference-cpu-startup.toml "$run/input.toml"
ln -s "$work/$label/system.prmtop" "$run/system.prmtop"
ln -s "$work/saved/stage-$stage.inpcrd" "$run/conditioned.inpcrd"
cp "$work/readback/conditioning.json" "$run/cpu-readback.json"
"$bin_dir/examples/phase3_amber_singlepoint" "$run/input.toml" "$work/forces" > "$work/point.log" 2>&1
python -B compare_membrane_point.py "$work/$label" "$work/point.log" "$work/forces" \
    --checkpoint "$run/conditioned.inpcrd" --readback "$run/cpu-readback.json" > "$run/fine-point.json"
(cd "$run" && "$bin_dir/gumol" --output-format json input.toml > stdout.json 2> startup.log)
python -B audit_reference_startup.py "$run" "$run/stdout.json" "$bin_dir/gumol" --records "$run"
```

The heating protocol requires trial and reference convergence on the exact input, followed by a 1 ps ramp to 303.15 K and a 1 ps hold with recorded GPU force calls. The reference has 266,965 atoms and the local Gumol device profile supports 50,000. Heating, strict-device pressure and checkpoint replay, and membrane observables at 310.15 and 330 K remain open. Independent review is assigned to final project QC. [Heating protocol](../../20261109/phase-02-build/membrane-heating-protocol-v1.json) · [Device limit](../../../../../gumol-gpu/src/profile.rs) · [Phase 4 tracker](../../../../../docs/study-readiness/phase-04-cxcr4-models.md)
