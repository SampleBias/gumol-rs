# Seeded membrane diagnostics and mesh-cost exploration

Status: **diagnostic only; membrane, WALP23 and protein production gates remain
open**. The [protocol](PROTOCOL.md), including the provisional investigation
triggers, was written before examining these runs. `summary.json` records the
results and coordinate checksums; `provenance.json` records input and executable
hashes. These three 2 ps simulations use different
velocity and thermostat seeds but share their initial configuration; they are
not independent equilibrated membrane samples.

## Setup and coordinate correction

We used the restored-pair Amber topology and the checksum-verified GROMACS
source described in the [previous report](../20261104/multiconfig/README.md).
Native double-precision GROMACS 2024.5 ran three 1,000-step simulations at
303 K with the settings in `seeded-popc.mdp`. GROMACS automatically increased
the neighbor-list interval from 20 to 50 and the list radius from 1.020 to
1.123 nm. It generated velocities instead of using the source GRO velocities.
The thermostat seeds were 52101–52103 and velocity seeds were 51101–51103.

An initial export used `gmx trjconv -ndec 9`, but inspection showed this
installation wrote GRO coordinates to only three decimal places; the GROMACS
trajectory also had some lipids split across periodic boundaries. Those
rounded-coordinate comparisons were discarded. In particular, OpenMM's
nonperiodic bonded terms cannot be evaluated correctly on split molecules.
`prepare_gmx_coordinates.py` now reads full-precision positions from
`gmx_d traj -ox -fp`, verifies atom names and residue ordering, reconstructs
bonded components under orthorhombic periodic boundaries, rejects unusually
long bonds or inconsistent cycles, and writes an Amber restart. It found 5,248
bonded components, consistent with 128 lipids and 5,120 waters. This identity
audit cannot distinguish identical-named atoms within the same residue; source
and converted topologies must already have the same order. Each Amber restart
was exported back to nine-decimal GRO for the GROMACS rerun, with maximum
coordinate difference 1.8e-15 nm. The restart rounding error relative to the
unwrapped positions was at most 5.1e-8 Å.

## Three-engine static comparison

For each endpoint, we reran the original source topology with a 10 Å cutoff,
no potential shift or dispersion correction, and a fine GROMACS PME reference
(`ewald-rtol = 1e-14`, target spacing 0.025 nm). Gumol used the corrected
Amber topology, target mesh spacing 0.25 Å and Ewald accuracy 1e-9; OpenMM
used its Amber topology and PME tolerance 1e-7. We subtracted Amber water
harmonic energies and forces solely for comparison with the source SETTLE
model, as in the previous report. At these rigid-water endpoints, the
subtracted water harmonic energy was approximately 2.7e-6 kJ/mol.

| Seed | Gumol − GROMACS energy, kJ/mol | Gumol force-component RMS difference, kJ/mol/nm | Maximum atom force difference, kJ/mol/nm | OpenMM force-component RMS difference, kJ/mol/nm |
| --- | ---: | ---: | ---: | ---: |
| 51101 | -0.22477 | 0.002436 | 0.02784 | 0.002687 |
| 51102 | -0.22523 | 0.002427 | 0.03062 | 0.002692 |
| 51103 | -0.22245 | 0.002393 | 0.02481 | 0.002652 |

No prespecified numerical investigation trigger was crossed for the Gumol
comparisons. This is not a scientific pass: the short shared-start runs do not
represent equilibrated diversity, the thresholds have not been independently
validated, and the Gumol and GROMACS dynamics were not compared. On the first
endpoint, changing the GROMACS reference from 1e-12/0.035 nm to 1e-14/0.025 nm
changed its energy by -0.13323 kJ/mol and its force-component RMS by 0.002177
kJ/mol/nm. The remaining reference uncertainty is comparable to the reported
force differences.

## Exploratory Gumol mesh scan

This scan was added after the initial comparison and used only the first
endpoint. It reused the same numerical triggers as a heuristic; it is not a
prospective validation of the selected spacing. The finer reference and
water-term treatment are the same as above.

| Gumol target spacing, Å | Energy difference, kJ/mol | Force-component RMS difference, kJ/mol/nm | Maximum atom difference, kJ/mol/nm |
| ---: | ---: | ---: | ---: |
| 0.25 | -0.22477 | 0.002436 | 0.02784 |
| 0.35 | -0.57166 | 0.005781 | 0.08060 |
| 0.40 | -0.92244 | 0.008814 | 0.11642 |
| 0.50 | -2.37257 | 0.020495 | 0.26463 |

The 0.50 Å setting crossed all three heuristic triggers on this endpoint. The
0.35 and 0.40 Å settings are candidates for **future** prospective testing,
not validated replacements; 0.40 Å is close to the chosen limits. Test settings
on new, suitably diverse configurations before choosing one for a pilot.

## Short-run cost observations

On an Intel i7-6700 CPU with four threads, the three GROMACS runs reported
7.40–7.70 ns/day for this bare POPC system, with the 0.12 nm dynamics mesh in
`seeded-popc.mdp`. A separate Gumol CPU smoke with the restored topology,
0.25 Å target mesh, 2 fs steps and 303 K completed 30 steps (60 fs) in 72.98 s,
including startup, equivalent to approximately 0.071 ns/day if extrapolated.
This extremely short observation is not a reliable production throughput
estimate, and these timings use different engines and numerical settings.
No GPU was accessible in this session. The Gumol run emitted the previously
documented type-based potential warnings; the static comparisons do not prove
all dynamic warnings harmless. The binary reported version `0.1.0-292e2b9`
even though the workspace was at `b31860b`; treat that embedded version as
stale and do not use it alone as build provenance.

## Reproduction outline

Use the environments and restored-pair files described in the previous report.
The simulation TPRs and trajectories were kept under `/tmp` and are not
committed. For each of `i = 1, 2, 3`, copy `seeded-popc.mdp` into a new run
directory, set `gen-seed = 51100+i` and `ld-seed = 52100+i`, and run:

```bash
gmx_d grompp -f input.mdp -c SOURCE.gro -p SOURCE.top -o run.tpr -po processed.mdp
gmx_d mdrun -s run.tpr -nt 4 -nb cpu -pme cpu -deffnm run
printf '0\n' | gmx_d traj -s run.tpr -f run.trr -ox positions.xvg -xvg none -fp
printf '0\n' | gmx_d trjconv -s run.tpr -f run.trr -o frame.gro -dump 2
python prepare_gmx_coordinates.py SOURCE.gro frame.gro positions.xvg AMBER.prmtop AMBER.inpcrd whole.inpcrd --time-ps 2
python restart_to_gro.py AMBER.prmtop whole.inpcrd whole.gro
```

The GRO from `trjconv` is used only for atom identity and box checks. Prepare a
native rerun TPR using the previous report's `gromacs-rerun.mdp` and original
source topology, rerun `whole.gro`, and export energies and forces as in that
report. Evaluate `whole.inpcrd` with the `amber_snapshot` example and
`compare_amber_snapshot.py --openmm-snapshot`; compare the resulting files
with `compare_gromacs_rerun.py`. Extract dynamics terms 8, 10, 12 and 14 with
`gmx_d energy`. `summarize_seeded_diagnostic.py` verifies the expected
checksums, seed records, finite values and output shapes given the resulting
directory structure. The previous report describes the coarser GROMACS mesh
used for the reference sensitivity check.

Before screening candidates, obtain equilibrated and independently prepared
reference configurations, predeclare scientific tolerances and ensemble
checks, complete the membrane and WALP23 gates, and prepare/validate the full
SOD3 and CXCR4 models. No candidate production trajectories or rankings are
reported here.
