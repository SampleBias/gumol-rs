# Study run records

## 2026-10-29: quick CPU suite

- Source: commit `acd07e5a1e1aa24eaedf5b915f7d51239e94d4eb`, clean at run start.
- Command: `python3 scripts/run-cases.py --suite quick --output-dir /tmp/gumol-study-20261029-quick`.
- Outcome: all five selected cases passed: CLI outputs, invalid input, reference forces, structure tools, and periodic geometry/damage. Other cases were not selected.
- Record: `20261029-quick/results.json`, case manifests, input copies, build and step logs, and generated work files. The paths in the original JSON identify the actual temporary execution location; this directory is a copy retained for analysis.
- Visualization input: `20261029-quick/cli_outputs/work/trajectory.xyz` (two atoms, two frames). Corresponding energies are in `energy.dat`. This is a software smoke case, not a scientifically parameterized experiment.
- Scope: reference-force checks include NIST Lennard-Jones fixtures; other passing checks establish fixture-specific software behavior, not validation of radiation or material predictions. No GPU or visualization execution was performed.

Generated trajectories and energy files are retained locally and excluded from Git under repository policy; back them up separately when preparing a paper or sharing results. Cargo test temporary artifacts are not generally retained by the runner.

## 2026-10-29: GPU suite attempts

- Source: commit `acd07e5a1e1aa24eaedf5b915f7d51239e94d4eb`; the runner reports a dirty tree because the prior untracked research records were present. No source changes were made for this run.
- Command: `python3 scripts/run-cases.py --suite gpu --output-dir <new directory>`.
- The sandbox attempt (`20261029-gpu-sandbox`) failed before compilation because Cargo could not write its dependency cache. The sandbox also hid NVIDIA device files.
- The host-access attempt (`20261029-gpu-host`) detected an NVIDIA GeForce GTX 1050 Ti with driver 580.178.04 and 4096 MiB, but failed while building `cudarc`: the CUDA toolkit header `include/cuda.h` was not found in its standard locations. No GPU test executed; the subsequent agreement step was not reached.
- Each directory retains the original JSON, manifest, stdout and stderr. JSON paths refer to the original temporary execution directory. No force, energy, virial, or GPU performance measurements were produced.

## 2026-10-29: GPU suite with CUDA 12.9

- Source: `acd07e5a1e1aa24eaedf5b915f7d51239e94d4eb`; untracked research records caused the dirty-tree flag.
- Hardware: NVIDIA GeForce GTX 1050 Ti, 4096 MiB, driver 580.178.04. CUDA 12.9 development components installed under `~/.local/cuda-12.9`; NVIDIA archive SHA-256 checks passed.
- Command: `CUDA_ROOT=$HOME/.local/cuda-12.9 LD_LIBRARY_PATH=$HOME/.local/cuda-12.9/lib python3 scripts/run-cases.py --suite gpu --output-dir /tmp/gumol-study-20261029-gpu-cuda12`, run with host GPU access.
- Outcome: strict GPU agreement case passed. GPU library step: 11 passed; LJ and Coulomb integration step: 14 passed; no ignored tests. See `20261029-gpu-cuda12/results.json` and its logs for commands and tolerances. The original JSON paths refer to the execution directory.
- These are force, energy and virial agreement checks on included fixtures, not performance measurements or a general validation of all GPU workflows.
