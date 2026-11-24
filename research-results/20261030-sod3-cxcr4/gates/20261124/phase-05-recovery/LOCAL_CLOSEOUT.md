# Phase 5 local execution and recovery closeout

On 24 November 2026 the local CPU engineering build completed its representative-input, publication and recovery checks. The tested controls span 1 fs constrained NVT and semi-isotropic molecular NPT, plus the opt-in 2 fs fixed-cell profile at both study thermostat targets. The Phase 1 matrix, actual inputs, numerical controls, stream assignments and native resource measurements remain bound to each attempt. [Earlier water, POPC and reference comparisons](../../20261123/phase-05-recovery/README.md) · [E343D run settings and measurements](README.md) · [Closeout receipts](local-closeout.json)

## Recovery across local filesystems

Both E343D cases used the original terminal digest for their two-segment chain. The backup tool copied the 266,962-atom attempts from Btrfs to tmpfs, verified the records and payloads without launching the archived executable, and restored the chain to a fresh Btrfs directory. A separate process used the pinned worker to verify the native outputs. Continuing from restored step 2 regenerated steps 3 and 4 at both 310.15 K and 330 K. The trajectory, samples and terminal checkpoint of each new segment matched its original bytes. The receipt includes both terminal pins, the hashes of all three artifacts and the measured memory and wall time. The tmpfs copy exercises a filesystem boundary on the same Linux host. [Transfer and replay evidence](local-closeout.json) · [Commands for creating, verifying and restoring a backup](../../../../../docs/study-readiness/phase-05-local-execution.md#transfer-and-restore-a-published-chain)

A separate attempt supplied an incorrect parent digest. The runner returned exit code 1 and recorded failure before propagation. After copying the failure record and its partial files to tmpfs, another process verified its stage, reason and file hashes against the original failure-record digest. Regression tests also cover a missing parent, an interrupted backup, incorrect pins, modified files, reuse of an existing destination and restore from a prefix. [Failure receipt](local-closeout.json) · [Runner tests](../../../../../scripts/test_study_attempt.py)

## SOD3 static staging

| Construct | Atoms in the solvated box | Verified common backbone indices |
| --- | ---: | ---: |
| Reference | 309,516 | 2,624 |
| C195S | 309,528 | 2,624 |
| R213G | 307,539 | 2,624 |
| N180A/R186A | 311,606 | 2,624 |

For each box, the topology, original coordinates, solvent-relaxed restart and shared selection table matched the Phase 3 endpoint audit. The selection for the engineering specification consists of the construct's Amber indices from the `core_backbone` rows, in source order, one decimal index and newline per row. The planner joined replicate 1 to both screen temperature rows for each construct. Gumol's `--validate --output-format json` on `solvent-relaxed.toml` recovered the atom counts above with zero steps. The eight generated specifications record input and matrix bindings. SOD3 dynamics requires resolution of the hydrated zinc-force disagreement and approval of a study metal model. [Input hashes and validation records](local-closeout.json) · [Phase 3 model decision](../../../../../docs/study-readiness/phase-03-sod3-models.md)

To repeat staging, rebuild the reduced-state boxes using the Phase 3 preparation instructions. Use each box's `system.prmtop` and `solvent-relaxed.inpcrd` with the matching selection column. The matrix uses the package label with the trailing `_mature` removed. [Package reproduction](../../20261108/phase-03-sod3/SOLVATED_PANEL.md) · [Source selection columns](../../20261108/phase-03-sod3/solvated-panel/atom-selections.tsv)

## Open production requirements

- Freeze the scientific protocols and inputs for the intended runs, including SOD3 metal chemistry and CXCR4 heating and membrane qualification. Verify checkpoint and output continuity on the resulting settings.
- Exercise strict-device restart on qualifying hardware. The local Gumol GPU profile supports 50,000 atoms. The full-size CXCR4 and SOD3 boxes exceed that limit.
- Exercise restoration on a second machine using the selected deployment storage and a terminal digest retained under independent custody. Verify the service's durability guarantees there.
- Carry the independent software and evidence review into final project QC under the owner's existing decision. The short local runs contribute zero production or pilot time. [Phase 5 acceptance checklist](../../../../../docs/study-readiness/phase-05-execution-and-recovery.md#acceptance-gate) · [Build policy](../../../../../docs/study-readiness/BUILD_VALIDATION_POLICY.md)
