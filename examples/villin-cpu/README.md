# Villin CPU benchmark

Run a short molecular dynamics trajectory of the N68H villin headpiece in water with the ordinary Gumol CLI. The public OpenMM example has 35 protein residues and 8,867 atoms including solvent and ions. Each repeat starts from the same coordinates and seeds. The measured quantity is the cost of running this specific example on one CPU thread. [Public starting structure](https://github.com/openmm/openmm/blob/master/wrappers/python/openmm/app/data/test.pdb) · [Earlier three-configuration force validation](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VILLIN_XML_AMBER_RESULT.md)

## Measured baseline

Gumol revision `3a498de` ran the three 200-step repeats on one thread of an Intel Core i7-6700 on 29 November 2026. The median was **0.859 seconds per step (0.1006 ns/day)**, with individual rates of 0.0993, 0.1006 and 0.1030 ns/day. All three trajectories had the same SHA-256. The starting-frame force comparison passed all 26,601 components and the absolute potential-energy error was 0.0432 kJ/mol against a 1.152 kJ/mol limit. [Timing and force measurements](baseline/benchmark.json)

All 30 saved frames passed readback. An independent fit of the saved coordinates agreed with Gumol within 0.00000033 Å. At step 200 the fitted backbone RMSD relative to step 20 was 0.3069 Å. The first repeat also opened with its PDB in PyMOL as ten frames of 8,867 atoms. [Per-frame measurements](baseline/rmsd.csv) · [Readback record](baseline/readback.json)

![Fitted villin Cα RMSD from 0.02 to 0.20 ps during the first CPU repeat](baseline/villin-rmsd.png)

## Run locally

From the repository root, use a Linux host, a release build with PME, and a Python environment with NumPy, OpenMM, ParmEd, Chemfiles and vl-convert-python. The recorded run used Python 3.12, NumPy 2.5.4, OpenMM 8.6.1, ParmEd 4.3.1, Chemfiles 0.10.4 and vl-convert-python 1.9.0.post1. The output directory must be new. The optional `--cpu N` selects one logical CPU available to the process.

```sh
cargo build --release --locked -p gumol --features pme --bin gumol --example phase2_pme_configured_virial
out=dev_archive/generated/villin-example
python -B examples/villin-cpu/benchmark.py "$out"
python -B examples/villin-cpu/readback.py "$out"
```

The first command in Python checks the installed structure and ff14SB/TIP3P XML files against the archived digests, regenerates the Amber inputs with the XML atom masses, and verifies the starting coordinates. It compares native PME energy and all 26,601 starting-frame force components against OpenMM Reference direct Ewald at the archived tolerances. The Amber topology writer includes a creation timestamp. The benchmark records the digest of the actual topology used for all three repeats. [Preparation and tolerances](../../research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VILLIN_XML_AMBER_INDEPENDENT_PROTOCOL.md)

Each repeat then invokes `gumol --output-format json run.toml` in a fresh directory. The run uses a fixed box, velocity Verlet at 1 fs and a 300 K CSVR thermostat. The force calculation uses the same 10 Å cutoff, order-6 PME and flexible water as the starting-frame check. Gumol writes positions, velocities and the fitted Cα RMSD every 20 steps. The reported process wall time includes input loading, velocity initialization, all 200 steps, analysis, trajectory output and shutdown. The ns/day figure expresses that 0.2 ps workload at its observed wall-clock rate. [Simulation input](run.toml) · [Backbone selection](backbone.toml)

## Read the result

Open `run-1/villin.trr` with `villin.pdb` for visualization. The corresponding Amber topology is `villin.prmtop`. The readback checks the PDB and Amber atom order, all ten frame steps and timestamps per repeat, fixed box dimensions and finite coordinates. It fits the 35 Cα atoms to the first saved frame at 0.02 ps and checks agreement with Gumol within 0.0001 Å on every frame.

| Output in the run directory | Contents |
| --- | --- |
| `benchmark.json` | CPU, engine revision and binary hashes, input hashes, force comparison, all three timings and median |
| `readback.json` | Frame counts, trajectory repeatability and largest RMSD difference |
| `rmsd.csv` | Gumol and independently fitted trajectory RMSD for every frame and repeat |
| `villin-rmsd.png` | Backbone motion during the first repeat |

The Amber reader reports two connected four-atom paths in Pro21 without proper torsion parameters. Both paths also lack an explicit proper torsion in the OpenMM XML-derived system. The fresh force comparison measures agreement for the complete starting frame. This short trajectory demonstrates execution, performance and structural readback. Equilibrium and folding behavior require separate sampling.
