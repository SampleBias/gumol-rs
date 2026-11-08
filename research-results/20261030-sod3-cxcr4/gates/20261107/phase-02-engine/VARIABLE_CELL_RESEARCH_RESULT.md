# Experimental variable-cell capture result

**Result: bounded research capture and readback passed; production and the
membrane gate remain open.** The [protocol](VARIABLE_CELL_RESEARCH_PROTOCOL.md)
uses the previously compared two-dimer, 1 fs experimental barostat fixture.
The [recorded smoke result](variable-cell-research-result.json) contains 100
post-step frames; their decoded TRR coordinates, velocities, cells, times and
steps agree with the live trace, and successive cell changes agree with the
recorded scales. The result includes hashes of the binaries, fixture, workflow,
source trees, lockfile, trajectory and trace. The temporary trajectory and
trace are not stored in the repository and may no longer exist. The smoke test
itself derived the record pin; this is not independent authentication.

Build the two release examples and invoke the research workflow:

```bash
cargo build --release --example phase2_variable_cell_capture --example phase2_variable_cell_read
python3 research-results/20261030-sod3-cxcr4/variable_cell_research.py create NEW_DIRECTORY
python3 research-results/20261030-sod3-cxcr4/variable_cell_research.py verify NEW_DIRECTORY --record-sha256 INDEPENDENT_RECORD_SHA256
```

The directory must not exist. The workflow publishes `record.json` only after
successful readback and verification. A failed pre-publication run leaves no
completed record and must be retried in a new directory. The link that creates
`record.json` is the publication point: if the final directory sync fails or a
process stops afterward, a record may be visible with uncertain durability.
Treat that call as failed and independently verify any surviving record. Tests
cover these cases as well as mismatched cell and scaling, modified files,
incorrect pins and attempts to reuse an output directory.

The initial successful exploratory capture preceded clarification of this
post-publication sync behavior. The protocol was corrected and the final smoke
and failure-injection tests were rerun; numerical tolerances were unchanged.
An initial attempt to invoke the Python tests from the wrong working directory
failed to find the test files; the corrected commands passed.

This workflow is a fixed, synthetic fixture using an experimental barostat
without a thermostat. It is not the versioned isolated Amber run, a restart,
a variable-cell offline-analysis record, or a POPC screen input. Checks do not
authenticate the producer or libraries, prove the physics, or close the
concurrent-writer windows. It cannot provide the required 50 ns pressure-coupled
membrane replicas. GPU execution was not tested.
