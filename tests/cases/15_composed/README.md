# PDB ionization, simulation and output analysis

Difficulty: hard. Classification: exploratory. This synthetic workflow validates a PDB, generates an ionization view, runs a short MD job on that view, and checks the energy and trajectory artifacts. Separate library tests check the analysis functions. It is a software integration smoke test, not a parameterized protein study.

Ionization is deterministic and the simulation has no randomized velocities. Run from the repository root with `python3 scripts/run-cases.py --case composed_workflow`. See the [case library](../README.md).
