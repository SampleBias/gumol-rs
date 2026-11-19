# Phase 2 inventory and next implementation — 17 November 2026

**Phase 2 remains open.** This is a working snapshot of the
[closure plan](phase-02-closure-plan.md), not a new acceptance criterion or
a production selection. Existing dirty and untracked files were present before
this inventory; their authorship and eventual inclusion have not been resolved.
Git HEAD was `08d7ff361fb42d30dc3d725964c6b651f31e1d57`, with a dirty worktree.
The current constraint source hash remains
`a17379eb0cd2e4b7f86c264275392b610eff7489f66bd4ab157a0e0273a7bbe4`.

| Work | Existing evidence | What is still required |
| --- | --- | --- |
| Candidate and provenance | [Candidate](phase-02-candidate-20261116.md) and [matrix](phase-02-evidence-matrix-20261116.md) describe a local CPU development route. | Freeze the actual source, systems, settings, hardware and reference environments; preserve recoverable evidence outside this host. |
| Forces and topology | Water and scoped full POPC/WALP static and conditional reference checks exist. | Cover representative states and every selected system and path, including actual SOD3 metal and CXCR4 models when available. |
| Constraints and pressure | Constraint ordering has bounded CPU controls; molecular Monte Carlo trial arithmetic has independent comparisons. | Qualify the current candidate over longer trajectories, pressure conventions, devices and ensembles. The saved-state 2 fs branched constraint guard and historical pressure replay failures remain open. |
| Restart | POPC and WALP eight-step split controls passed at accepted and rejected proposal boundaries. Small-system tests compare continuation and checkpoint state. | Check full-system random streams and proposal counters, longer split points, output and history continuity, invalid checkpoints and interruption recovery. |
| Hardware and performance | Historical 1,000-step GPU water pressure tests and a 100-step Hugging Face fixed-cell POPC CPU/GPU comparison passed their scoped checks. | Measure and validate the **current moving pressure-coupled** membrane route, including no-fallback device counters, restarts and sustained cost, on the target hardware. |
| Physical membrane sampling | One 1 ps engineering pilot per membrane passed its scoped audits. | Freeze equilibration, stationarity and observable criteria; perform the required separately equilibrated five 50 ns POPC replicas and WALP checks, after earlier gates and run authorization. |
| Study models and closeout | SOD3 and CXCR4 preparation is tracked separately. | Supply completed models and metal parameters, complete applicable gates and record a traceable closure decision. |

## Checks made for this inventory

- `sha256sum -c SHA256SUMS` in the local staged evidence package passed all
  nine entries, including five archives. This verifies against the local
  checksum file; it does not establish provenance, restoreability, complete
  coverage or an independent backup. The package is approximately 1.6 GiB.
- `cargo test --offline -p gumol-sim --lib constrained_npt_components_reproduce_split_trajectory`
  and `cargo test --offline -p gumol-sim --lib simulation_npt_checkpoint_resumes_without_setup_projection`
  each passed one small-system test.
- From `scripts`, the retained reference environment's absolute Python path
  ran `python -m unittest test_phase2_current_build_water_control test_phase2_order_membrane_control test_phase2_validate_pressure_reference`:
  eight tests passed. An initial invocation from the repository root failed
  on module search paths; system Python then lacked OpenMM. The retained
  environment is `dev_archive/generated/phase2-reference-env-20261110`.
- `nvidia-smi` could not communicate with the local driver. No local GPU run
  was performed. The `/tmp/gumol-phase2-order-candidate-20261116` tree used
  by `scripts/phase2_accepted_restart.py` is currently absent; rerunning that
  script requires verifying and restoring its historical pinned inputs first.

These are development checks, not a new independent scientific comparison.

## Next implementation sequence

1. Extend the full-membrane restart control to capture and compare the final
   uninterrupted and split-run checkpoint components, including thermostat
   and barostat random state and proposal counters, at accepted and rejected
   boundaries. Keep the existing per-step geometry and state limits, record
   new protocol, source and input hashes before execution, and preserve failed
   or incomplete runs. Do not infer long-run qualification from this bounded
   comparison.
2. Build a moving POPC/WALP molecular-MC GPU benchmark from the current
   candidate with explicit device-required and no-fallback checks, CPU
   comparisons, pressure proposals, constraint history, checkpoints and
   bounded runtime. First validate the runner and its failure handling locally
   where possible. Predeclare comparison limits, input identity, run ordering
   and output retention before collecting GPU evidence.
3. Once that runner is ready, prepare a specific Hugging Face Jobs proposal:
   private input and output handling, GPU/image compatibility, single-attempt
   timeout, applicable current price and total spending cap, expected outputs,
   and stop rules. Obtain authorization for that concrete paid job before
   submission. Do not assume an earlier approval authorizes another job.
4. Use measured moving-path results to plan performance work and a realistic
   allocation; complete force-field, trajectory and sampling gates in parallel
   with model preparation. A GPU capacity pass alone cannot close Phase 2.

The prior [RTX result](../../research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/CLOUD_RTX_POPC_CAPACITY_RESULT.md)
measured about 0.129 ns/day for a fixed-cell POPC run at 1 fs. Its illustrative
250 ns extrapolation was roughly 388 days with five continuously running
workers, before equilibration and pressure/output overhead. It is not a
forecast for the moving candidate, but demonstrates why a measured execution
and budget plan is a critical gate rather than an administrative detail.
