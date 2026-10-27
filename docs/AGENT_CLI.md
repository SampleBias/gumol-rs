# Agent CLI contract

Gumol exposes a non-interactive command-line contract intended for coding
agents, CI jobs, and workflow orchestrators. The traditional invocation remains
supported:

```bash
gumol simulation.toml
```

## Recommended workflow

Validate before committing compute resources:

```bash
gumol --validate --output-format json simulation.toml
```

Validation constructs the system and simulation configuration and loads
referenced structures and potential files. It does not run dynamics, invoke the
radiation report, or open/truncate configured output or log destinations.
Output types, positive frequencies, and custom template syntax are checked
during validation. Destination availability is checked when a run starts.
Negative step counts, non-finite numbers, invalid timestep bounds, and
out-of-range PKA indices are configuration errors (exit code 3).

Perform a bounded smoke run without changing the input file:

```bash
gumol --steps 1 --no-radiation --output-format json simulation.toml
```

Run the requested workload:

```bash
gumol --output-format json simulation.toml
```

Add `--gpu` to request GPU acceleration. Inspect both `gpu_requested` and
`gpu_active` in the result because Gumol safely falls back to CPU when GPU
support is unavailable.

For benchmarks and GPU-required jobs, use `--require-gpu` instead. It implies
`--gpu`, rejects `--validate`, and exits with code 4 if CUDA initialization,
compatibility, a force calculation, or the requirement for at least one actual
GPU force calculation fails. It does not require bonded terms or electrostatics
to run on the GPU: these remain CPU calculations in the hybrid provider.

## Stream contract

In JSON mode:

- stdout contains exactly one newline-terminated JSON object;
- human-readable logs and warnings go to stderr;
- `schema_version` is currently `2`;
- success and failure are primarily indicated by the process exit code.

Example validation result:

```json
{"schema_version":2,"status":"ok","operation":"validate","input":"simulation.toml","version":"0.1.0-abc1234","atoms":125,"steps":1000,"radiation":false}
```

Example run result:

```json
{"schema_version":2,"status":"ok","operation":"run","input":"simulation.toml","version":"0.1.0-abc1234","atoms":125,"steps":1,"radiation":false,"gpu_requested":true,"gpu_active":false,"gpu_force_calls":0,"gpu_fallback_calls":0,"gpu_errors":0,"elapsed_ms":12,"completed_steps":1,"physical_time_fs":1.0,"cascade_report":null}
```

Example error result:

```json
{"schema_version":2,"status":"error","phase":"input","input":"missing.toml","message":"can not find 'missing.toml'","exit_code":3}
```

### Actual progress and cascade budgets

Run results add three fields within schema 2; existing fields are retained:

- `steps`: requested/resolved integration budget, including a `--steps` override.
- `completed_steps`: integration steps actually performed during this run.
- `physical_time_fs`: sum of the timesteps actually used; zero for a zero-step
  MD/cascade run, and `null` for Monte Carlo or minimization.
- `cascade_report`: `null` for other propagators; otherwise contains `completed`,
  `total_steps`, `physical_time_fs`, counts for `equilibration_steps`,
  `ballistic_steps`, `thermal_spike_steps`, `relaxation_steps`, and `frenkel_pairs`.

Cascades execute through the normal step loop. `--steps 0` prepares/finalizes
outputs and analysis but performs no integration or PKA injection. Positive
budgets can stop a cascade partway through its phases; this is successful bounded
execution, with `cascade_report.completed: false`. A cascade may also finish
before exhausting its budget. Consumers should use `completed_steps` for actual
work and `cascade_report.completed` for phase completion.

For compatibility with existing cascade inputs, TOML `nsteps = 0` resolves to
the sum of equilibration, maximum cascade, and relaxation phase budgets.
An explicit CLI `--steps 0` overrides that resolved budget. Other propagators
continue to interpret TOML zero as zero steps.

Each cascade output honors its own `frequency`; if omitted, it inherits
`cascade.output_frequency`. That cascade default may be zero to disable
periodic writes. Explicit per-output frequencies must be positive. Setup and
finish hooks still run, and cadence uses the global system step in all phases.

### Migration from schema 1

`gpu_active` now means `gpu_force_calls > 0`, not merely that a provider was
installed. A partially accelerated run can have both `gpu_active: true` and
nonzero fallbacks. Counters cover force-provider calls, including integrator
setup; they are not MD step counts. `gpu_fallback_calls` counts calls rejected
by an installed GPU provider; it stays zero when initialization/compatibility
prevented installation. `gpu_errors` counts CUDA errors during force calls,
not initial device setup errors. The error object retains its existing shape.

Use `--require-gpu` for an unambiguous GPU execution gate. Existing consumers
must accept schema 2 explicitly before relying on the changed `gpu_active`
meaning. Command-line parsing errors use exit code 2; in JSON mode they now
emit the same single error-object shape with `phase: "arguments"` and an empty
`input` (the arguments have not been successfully parsed). Text-mode argument
errors and explicit `--help`/`--version` retain Clap's normal presentation.

## Exit codes

| Code | Meaning |
|------|---------|
| `0` | Validation or simulation completed successfully |
| `2` | Invalid command-line arguments (generated by Clap) |
| `3` | Input/configuration/structure validation failed |
| `4` | Radiation, simulation, or required GPU execution failed |

Agents should treat any other nonzero code as an unexpected process or platform
failure.

## Options useful to agents

| Option | Purpose |
|--------|---------|
| `--validate` | Check configuration and referenced inputs without executing |
| `--output-format json` | Emit the versioned machine-readable status object |
| `--steps N` | Override TOML `nsteps` for bounded runs |
| `--no-radiation` | Skip the optional pre-run radiation report |
| `--gpu` | Request GPU acceleration, with safe CPU fallback |
| `--require-gpu` | Require actual GPU pair-force execution; fail on fallback |
| `--quiet` | Suppress informational logs; errors remain on stderr |

Use an orchestrator-level timeout for resource control. Gumol does not prompt
for input, so stdin can be closed in unattended environments.

## Structure tools

`gumol pdb` reads a residue-faithful PDB, writes one, or builds an extended
peptide. These commands stand on their own. A simulation that omits
`pdb_reader` still loads through Chemfiles, and Amber `prmtop` input is
unchanged.

```bash
gumol pdb validate --output-format json structure.pdb
gumol pdb write --structure structure.pdb --output copy.pdb --output-format json
gumol pdb peptide --sequence ACDEF --conformation extended \
  --output peptide.pdb --output-format json
```

`--output-format` and `--quiet` may sit before or after `pdb`. `--validate` on
`pdb write` and `pdb peptide` checks the structure and does not create or
truncate `--output` or `--topology-json`.

Tool JSON is a separate contract from simulation JSON:

- stdout is still exactly one JSON object, and logs stay on stderr;
- `schema_version` is `1` and `family` is `tools`;
- simulation results stay on schema 2 and do not carry `family`.

A successful read reports `atoms`, `residues`, `chains`, `models`,
`alt_loc_dropped`, `gaps`, `standard_residues`, `solvent_residues`,
`other_residues`, `bonds`, `bond_source` (`conect` or `residue-library`),
`has_cryst1`, and `elapsed_ms`. The operation is `pdb-validate`, `pdb-write`,
or `pdb-peptide`. A peptide result also includes `sequence`, `conformation`,
and `side_chains` (`cb_only`).

```json
{"schema_version":1,"family":"tools","status":"error","phase":"input","input":"broken.pdb","message":"line 1: truncated ATOM line","exit_code":3}
```

Exit codes match the simulation contract: 2 for arguments, 3 for a bad
structure or sequence, 4 when a requested write fails. Argument errors for a
command line that contains `pdb` use the tool object above, including an empty
`input` when parsing fails before the file is known.

A system can select the same reader without leaving the simulation command:

```toml
[[systems]]
file = "structure.pdb"
pdb_reader = "native"
```

`pdb_reader` must be `native`, and the file must end in `.pdb`. Omit the key
to keep Chemfiles. When both `CRYST1` and `cell` are present, `cell` wins.
