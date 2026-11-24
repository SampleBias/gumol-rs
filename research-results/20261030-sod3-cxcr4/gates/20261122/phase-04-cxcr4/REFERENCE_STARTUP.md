# Phase 4 local model-build closeout · 23 November 2026

All eight CXCL12–CXCR4–Gi membrane inputs passed the sequence, mapping, Amber import and static force checks. Reference start 41001 also passed unrestrained fixed-cell conditioning and completed a native Gumol CPU startup. The local build closes at that point. Full membrane qualification remains open. [Eight input packages and assumptions](MEMBRANE_PREPARATION.md) · [Phase 4 tracker](../../../../../docs/study-readiness/phase-04-cxcr4-models.md)

## Reference measurements

The earlier stage-9 restart had 639.13 kJ/mol/nm on Giα Asp26 CG. Constrained damping allowed the bonded protein atoms to move together. A whole-box trial lowered the peak atom force to 85.93 and left seven waters above the residue limit. The retained branch damped the solute for 100 half-femtosecond steps, with velocity retention 0.85, and reached a peak of 79.52. Rigid translations and rotations of 19 waters then lowered the full potential by 0.152 kJ/mol. The final evaluation used the original force field, fixed cell and zero restraints on every particle. [Historical failure](membranes/conditioning/checkpoint-readback.json) · [Retained branch](membranes/conditioned/CXCR4_reference-41001/conditioning.json)

| Check on the saved reference | Measured | Limit |
| --- | ---: | ---: |
| Projected force component RMS, kJ/mol/nm | 1.254 | ≤ 10 |
| Maximum projected atom force, kJ/mol/nm | 66.876 | ≤ 100 |
| Maximum residue RMS, kJ/mol/nm | 23.341 | ≤ 25 |
| Maximum relative constraint error after coordinate readback | 1.19 × 10⁻⁷ | ≤ 10⁻⁴ |
| Intermolecular heavy-atom pairs closer than 2 Å | 0 | 0 |

The CPU readback used the serialized stage-12 coordinates, SHA-256 `910350c7429648a41181ffb859cb1ab22cb43ef5ccc97b732cef50cfc8a8fa1b`. A separate CPU replay of the rigid-water solve from stage 11 reached 66.886 and 23.334 kJ/mol/nm for the atom and residue peaks. Its coordinate digest differs from the mixed-precision preparation. [Saved coordinates](membranes/conditioned/CXCR4_reference-41001/conditioned.inpcrd.xz) · [Exact CPU readback](membranes/conditioned/CXCR4_reference-41001/cpu-readback.json) · [CPU solver replay](membranes/conditioned/CXCR4_reference-41001/water-replay-cpu.json)

At the startup PME mesh of 256 × 270 × 350, Gumol and OpenMM differed by 0.00000967 kJ/mol per atom in potential energy and 0.00618 kJ/mol/nm in force-component RMS. The declared limits are 0.01 and 2, respectively. The maximum atom-vector difference was 0.093 kJ/mol/nm. Each engine also passed all three projected-force limits on this mesh. [Fine-grid comparison](membranes/conditioned/CXCR4_reference-41001/fine-point.json)

Gumol ran four 1 fs velocity-Verlet steps with hydrogen-bond and rigid-water constraints, a 50 K CSVR target and a fixed cell. Temperatures at the four steps were 49.22, 46.84, 43.42 and 39.63 K. Every step covered 235,151 constraints. The maximum relative error was below 1.0 × 10⁻¹⁰ and the volume stayed at 2,879,719.896 Å³. The process took 72.24 s wall time with peak resident memory of 9,129,716 KiB. The raw archive includes stdout, diagnostics, temperatures, volume and the complete constraint history for re-audit. Gumol's type-based diagnostics also report absent generic interactions. The Amber importer installs indexed bonded terms and omits zero-coefficient Lennard-Jones pairs. The eight-package audit covers the 54 proper-dihedral paths without active source terms. [Native input](membranes/reference-cpu-startup.toml) · [CPU startup](membranes/conditioned/CXCR4_reference-41001/cpu-startup.json) · [Raw records](membranes/conditioned/CXCR4_reference-41001/startup-records.tar.xz) · [Timing](membranes/conditioned/CXCR4_reference-41001/startup-timing.json)

## Remaining qualification

The table records the 23 November closeout. Subsequent per-model results are in the [24 November panel record](PANEL_CONDITIONING.md).

| Scope | Status at local closeout |
| --- | --- |
| Other seven membrane starts | All passed static import and force comparison. Their unrestrained fixed-cell endpoints and dynamics remain pending. Preliminary fixed-cell attempts on reference 41002 and R334X 41001 stopped at stage 0. One exposed variation between repeated mixed-precision energy evaluations at unchanged coordinates. The conditioning program now evaluates a zero-iteration measurement once. |
| Reference heating | The four CPU steps cover startup. The selected 1 ps ramp from 50 to 303.15 K and 1 ps hold still require a qualified run and end-of-hold checks. [Heating protocol](../../20261109/phase-02-build/membrane-heating-protocol-v1.json) |
| Strict Gumol GPU pressure and restart | Pending by owner direction. The local GTX 1050 Ti uses a 50,000-atom Gumol profile. The reference contains 266,965 atoms. Qualification requires eligible hardware, recorded device use, semi-isotropic pressure trials and checkpoint continuation and replay on the heated receptor. [Device limits](../../../../../gumol-gpu/src/profile.rs) · [Dispatch check](../../../../../gumol-gpu/src/dispatcher.rs) |
| Scientific acceptance | The applicable Phase 2 ensemble benchmarks and receptor-bound equilibration at 310.15 and 330 K remain open. Prespecify sampling and stationarity criteria for bilayer area, thickness, lipid order and receptor insertion before using those trajectories. Independent input and evidence review is assigned to final project QC. [Phase 2 closeout scope](../../../../../docs/study-readiness/phase-02-development-closeout-decision-20261119.md) |

## Replay the retained reference

Run from this directory using the pinned Python environment and the release PME build in the [preparation instructions](MEMBRANE_PREPARATION.md). All generated files go into a fresh scratch directory.

```sh
phase_dir=$PWD
repo_root=$(git rev-parse --show-toplevel)
bin_dir=${CARGO_TARGET_DIR:-$repo_root/target}/release
work=$(mktemp -d)
records=$phase_dir/membranes/conditioned/CXCR4_reference-41001
tar -xJf membranes/reference.tar.xz -C "$work"
package=$work/CXCR4_reference-41001
mkdir "$work/saved" "$work/startup"
cp "$records/conditioning.json" "$work/saved/conditioning.json"
xz -dc "$records/stage-11.inpcrd.xz" > "$work/saved/stage-11.inpcrd"
xz -dc "$records/conditioned.inpcrd.xz" > "$work/saved/stage-12.inpcrd"
export OPENBLAS_NUM_THREADS=1 OPENMM_CPU_THREADS=2 RAYON_NUM_THREADS=2
python -B condition_membrane.py "$package" "$work/readback" --resume "$work/saved" --measure
python -B condition_membrane.py "$package" "$work/water-replay" --resume "$work/saved" --resume-stage 11 --relax-water
cp membranes/reference-cpu-startup.toml "$work/startup/input.toml"
ln -s "$package/system.prmtop" "$work/startup/system.prmtop"
ln -s "$work/saved/stage-12.inpcrd" "$work/startup/conditioned.inpcrd"
"$bin_dir/examples/phase3_amber_singlepoint" "$work/startup/input.toml" "$work/forces" > "$work/point.log" 2>&1
python -B compare_membrane_point.py "$package" "$work/point.log" "$work/forces" \
    --checkpoint "$work/saved/stage-12.inpcrd" --readback "$work/readback/conditioning.json"
(cd "$work/startup" && "$bin_dir/gumol" --output-format json input.toml > stdout.json 2> stderr.log)
python -B audit_reference_startup.py "$work/startup" "$work/startup/stdout.json" "$bin_dir/gumol"
```

The retained mixed-precision preparation can also be replayed from [stage 9](membranes/conditioning/endpoint.inpcrd.xz). Restore it with its [stage history](membranes/conditioning/endpoint.json) as described in the preparation instructions. Run `--damp-solute --platform CUDA` from stage 9, select stage 11 with `--resume-stage 11`, then run `--relax-water --platform CUDA`. Both operations use OpenMM for preparation. The native startup uses Gumol.
