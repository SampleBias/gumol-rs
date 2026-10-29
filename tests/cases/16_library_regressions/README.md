# Core, simulation and input library regressions

Difficulty: hard. Classification: software. Runs existing Rust library suites and good/bad input fixtures from an isolated working directory. Individual tests control their seeds. Ignored tests remain ignored; passing this case does not establish complete API coverage or scientific calibration.

Run `python3 scripts/run-cases.py --case library_regressions`. See the [case library](../README.md).
