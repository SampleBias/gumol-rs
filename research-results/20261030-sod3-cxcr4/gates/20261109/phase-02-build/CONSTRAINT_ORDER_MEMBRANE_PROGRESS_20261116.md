# Constraint-order candidate: membrane control progress

**Completed bounded result: both POPC and WALP controls passed.** The
[prospective protocol](CONSTRAINT_ORDER_MEMBRANE_CONTROL_20261116.md) uses
the isolated ordering candidate and pre-existing full membrane inputs and
comparison limits. This is not a claim of equilibration, validated NPT
sampling, long-run restart or Phase 2 acceptance.

For POPC, all eight completed-step constraint records passed, with maximum
relative error `1.0000e-10`. Independent coarse and fine OpenMM reference
checks passed forces, trial energy differences, Metropolis costs, decisions
and mesh-convergence limits. Seven of eight pressure proposals were accepted,
and both lateral and normal moves occurred.

The candidate's eight-step uninterrupted trajectory passed the existing
comparison against the retained historical trajectory, including all trial
decisions. Its maximum position difference was `6.70e-12 nm`, velocity
difference `3.42e-10 nm/ps`, and box difference zero. The candidate checkpoint
after the rejected fifth proposal resumed successfully: all eight saved
states passed against the candidate uninterrupted trajectory, with maximum
position difference `1.25e-14 nm`, velocity difference `3.33e-12 nm/ps`,
box difference zero, and maximum relative constraint error `1.0000e-10`.
The split example checks this one rejected-proposal boundary; it does not
check all restart boundaries or independent long-time dynamics.

WALP's separate conditional check also passed eight-step constraint history,
the two OpenMM reference meshes, energy, force, trial-weight and decision
checks, and lateral/normal and acceptance/rejection coverage. Seven of eight
trials were accepted; maximum relative constraint error was `1.0000e-10`.
An independently recomputed partial assessment and its input hashes are in
`dev_archive/generated/phase2-recovery-20261110/constraint-order-walp-conditional-partial-20261116-v1.json`,
SHA-256 `16fdfd22119a23209954e2b3ce2516c6c1c22bd5f43bc5aa092500e474712bb2`.

WALP's uninterrupted trajectory also passed the retained historical
comparison, including all decisions. The rejected-fifth-proposal split
checkpoint matched the candidate uninterrupted trajectory at every saved
state: maximum position error `1.07e-14 nm`, velocity error
`2.85e-12 nm/ps`, and cell error zero. Its maximum relative constraint error
was `1.0000e-10`.

The completed POPC local partial result is
`dev_archive/generated/phase2-recovery-20261110/constraint-order-membrane-control-20261116-v1/popc/result.json`,
SHA-256 `386b079baf6e618c4ca475bb2ee74ef6bdbba5bbfd3e9ec4ce5a15fdff57ba66`.
The separate launch record has SHA-256
`54fcfdd2fbba5a07b4bda69b8c65f7570399601d6cb1a2d5d38094408a453b21`.
The final machine manifest at
`dev_archive/generated/phase2-recovery-20261110/constraint-order-membrane-control-20261116-v1/manifest.json`
has SHA-256 `f8ab214cb90c026a0a73cf08c1314fd1a78a1600334a5cc981d094550b37fddb`;
all 76 recorded output hashes were rechecked. These ignored local artifacts
require durable storage. The result tests just eight steps and one restart
boundary per system: equilibration, long-time NPT sampling, other restart
boundaries, pressure/virial conventions and target hardware remain open.
