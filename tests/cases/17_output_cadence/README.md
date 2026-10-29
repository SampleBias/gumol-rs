# Energy and trajectory output cadence study

Difficulty: hard. Classification: performance. This synthetic 1,000-atom argon case runs 100 steps with no output and with energy and XYZ output every 1 or 10 steps. It checks finite output values, atom counts, and cadence. Timings include process startup and file writes; they are single-run measurements, not statistically qualified speedup claims or scientific results.

Run `python3 scripts/run-cases.py --case output_cadence` multiple times, avoid other workloads, and compare distributions on the same machine. Results and output files are saved outside the repository. See the [case library](../README.md).
