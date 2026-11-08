# Isolated variable-cell research analysis v1

**Result: the versioned research analysis and its integrity tests passed;
Gumol's isolated Amber offline analysis remains fixed-cell.** The new
[protocol](VARIABLE_CELL_OFFLINE_V1_PROTOCOL.md) and
[workflow](../../../variable_cell_offline.py) snapshot an externally pinned
experimental variable-cell research record, trajectory and trace into a new
analysis directory. They verify the source before and after snapshotting,
read each frame's cell from the verified TRR, and create a schema-1 analysis
record bound to the source record, snapshots, result, workflow and protocol.
The output reports in-plane box area, not lipid area.

The [smoke result](variable-cell-offline-v1-result.json) verified all 100
frames of a separately generated synthetic capture. Its first and last in-plane
areas were approximately 899.85 and 885.03 Å². The smoke test derived its own
pins, so it demonstrates consistency rather than independent authentication.
Temporary trajectory files are not stored in the repository. Tests reject
wrong pins, unsupported sources, modified files and a changed result even when
its record digest is recomputed. They also cover incomplete output, refusal to
reuse an existing directory and a final sync failure after the record is linked.
After the publication link, a sync failure can leave a visible record with
uncertain durability; the operation failed and any surviving record requires
independent verification.

```bash
python3 research-results/20261030-sod3-cxcr4/variable_cell_offline.py create \
  --source RESEARCH_CAPTURE --source-record-sha256 SOURCE_SHA256 --output NEW_DIRECTORY
python3 research-results/20261030-sod3-cxcr4/variable_cell_offline.py verify \
  --analysis ANALYSIS_DIRECTORY --source-record-sha256 SOURCE_SHA256 \
  --analysis-record-sha256 ANALYSIS_SHA256
```

This is a separate experimental research format, not a new version of the
existing Gumol CLI's Amber `offline-analysis` or its fixed-cell capture format.
No topology or analysis selections are supplied, and the output cannot be used
as evidence for POPC area per lipid. Records and their hashes are unauthenticated,
trust the identified producer and decoder, and do not eliminate concurrent
writer races. A versioned, controlled Amber variable-cell producer and
trajectory-aware offline analysis remain future work.
