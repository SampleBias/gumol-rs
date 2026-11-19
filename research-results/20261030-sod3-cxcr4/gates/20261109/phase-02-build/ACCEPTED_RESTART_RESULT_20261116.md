# Accepted-proposal membrane restart result

**Both bounded controls passed.** The [prospective protocol](ACCEPTED_RESTART_PROTOCOL_20261116.md)
split after the fourth pressure proposal in the previously retained 1 fs
eight-step POPC and WALP trajectories; that proposal was accepted in both.
The executable was built from the current dirty candidate at Git HEAD
`08d7ff361fb42d30dc3d725964c6b651f31e1d57` with
`cargo build --offline --release --features pme --example phase2_npt_restart_validation`.
The initial build failed on an example argument type mismatch; it was corrected
before this run. The runner confirmed that the engine source matched the prior
candidate except for the documented comment and test-only changes.

| System | Max position difference, nm | Max velocity difference, nm/ps | Max box difference, nm | Max relative constraint error |
| --- | ---: | ---: | ---: | ---: |
| POPC | 1.24e-14 | 3.32e-12 | 0 | 1.00e-10 |
| WALP/POPC | 1.07e-14 | 3.02e-12 | 0 | 1.00e-10 |

All eight saved states per system passed the predeclared numerical and
constraint-count limits. The separately run small-system
`cargo test --offline -p gumol-sim --lib constrained_npt_components_reproduce_split_trajectory`
also passed; it checks multiple split timings and proposal streams for a
synthetic system, not these full membranes.

The local ignored result manifest is
`dev_archive/generated/phase2-recovery-20261110/accepted-restart-20261116-v1/manifest.json`,
SHA-256 `f0d3bbdb3013ba16aee400391c7df112f37df216866068f0620670c5279ca64b`.
The full source and binary hashes, per-case outputs and subprocess timings are
in the manifest. These same-engine, short CPU comparisons do not directly
check full-membrane random streams or proposal counters and do not establish
long-run restart, GPU behavior, equilibration or Phase 2 acceptance.
