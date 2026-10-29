# Gumol study and test cases

These cases combine isolated command-line workflows with selected existing Rust
regression tests. Difficulty describes the breadth of a case, not a claim about
scientific maturity. The case catalog and coverage map are in [COVERAGE.md](COVERAGE.md).

Requirements: Python 3.11+, Cargo, and the dependencies needed to build Gumol.
From the repository root:

```bash
python3 scripts/run-cases.py --list --suite full
python3 scripts/run-cases.py --suite quick
python3 scripts/run-cases.py --suite full
python3 scripts/run-cases.py --suite gpu
python3 scripts/run-cases.py --suite long
python3 scripts/run-cases.py --case composed_workflow
python3 scripts/run-cases.py --case output_cadence --output-dir /tmp/my-gumol-study
python3 -B scripts/test_case_runner.py
```

`--case` can be repeated and selects cases independently of `--suite`. The
quick and full suites are CPU-only; full includes quick. GPU and long cases are
separate. Strict GPU cases set `GUMOL_REQUIRE_GPU=1`: missing device/toolkit,
fallback where prohibited, and test failures fail the case. Cases not selected
are reported as skipped, never passed. A GPU suite invoked in a sandbox that
hides device files fails even if the host has a GPU. `--timeout` bounds each
step in seconds (default 1800).

A release CLI with `pme` is built when a case needs it; CUDA cases compile the
GPU feature through their Cargo tests. CLI steps run without a shell in a
separate case work directory. Selected Cargo tests run from the repository root
when their existing fixtures depend on relative paths; the general library and
input tests run from the isolated directory, which is important because some
input tests create and clean up output files in their working directory. Cargo
builds and Criterion measurements use the normal Cargo target directory.

Results default to a newly created `/tmp/gumol-cases-*` directory, printed at
the end. Open that directory's `index.html` in a browser to see the case
statuses, individual step summaries, test counts, and links to captured stdout
and stderr. `results.json` remains available for automation. `--output-dir` accepts a new directory outside the repository; it
will not overwrite an existing directory. Keep or remove it as desired. Each
case contains its manifest copy, separate stdout/stderr logs and work files.
`results.json` reports the source revision and dirty state, platform, compiler,
thread count, binary hash when relevant, GPU details when available, copied
input and manifest hashes, exact commands, durations, exit codes and outcomes.
Linked Cargo steps also report passed, failed and ignored test counts; ignored
tests do not count as passed.
A dirty-tree flag records that the revision alone cannot reproduce the code;
it does not capture the changes themselves. CLI file artifacts are preserved
for inspection in the case's `work` directory. Cargo tests may use their own
temporary directories, so their generated files are generally not retained.
Results are updated after each case. Exit 0 means all selected checks passed
(or performance cases completed as measurements); 1 means a case failed; 2
means the runner could not set up or validate the run.

## Case manifest schema, version 1

Every `*/case.toml` requires `schema_version = 1`, a unique lowercase `id`,
`title`, `difficulty` (`easy`, `medium`, `hard`), `suites`, `classification`
(`software`, `reference`, `exploratory`, `performance`), `features`,
`reference`, `seed`, and one or more `[[steps]]`. Each step has a unique
`name`, `kind` (`cli` or `cargo`), `args` array, and `exit_code`. An optional
`timeout_seconds` overrides the run timeout. CLI input files live under the
case's `input/` directory and are copied to the work directory. Paths checked
by the runner must be relative and stay inside that directory.

CLI steps can declare `json_equal` (exact top-level fields; stdout must be a
single JSON object), `present`, `absent`, `energy_steps` (exact step numbers,
four columns, finite energies), and `xyz_frames` (frame count, atom count and
finite coordinates). Cargo steps run `cargo test`; performance cases may also
run `cargo bench`. A test step must report at least one passing test, avoiding
false success from a mistyped filter. `workdir = "isolated"` runs a Cargo step
in the case directory using the root manifest; the default is the repository
root for legacy tests with relative fixture paths. Cargo's own assertions and
tolerances remain the source of truth for linked tests. A performance case has
status `measured`, not a correctness or speedup verdict.

The seeded and deterministic cases document their scope in the manifest.
Exploratory models check software invariants, not experimentally validated
predictions. Reference-checked dose identifies the pinned table and comparison
fixture; it is not certification. No performance threshold is inferred from a
single run. Do not change timesteps, cutoffs, or output frequency silently to
make a case pass or run faster.
