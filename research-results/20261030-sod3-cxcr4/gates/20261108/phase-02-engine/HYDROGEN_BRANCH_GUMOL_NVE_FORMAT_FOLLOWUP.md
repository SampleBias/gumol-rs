# Formatted-driver repeat

After the first passing NVE comparison, `cargo fmt --check` reported a
formatting difference in its Rust driver. Preserve the exact first-run source
as `hydrogen-branch-gumol-nve-original-example.rs.txt` and retain the
original report. Format the example, rebuild it, and repeat all four cases
with the unchanged `HYDROGEN_BRANCH_GUMOL_NVE_PROTOCOL.md` and comparator.
Write the repeat as `hydrogen-branch-gumol-nve-formatted.json`, without
overwriting the first run. Verify the preserved source matches the hash in
the original report and the formatted source differs only in whitespace and
the formatter's removal of an optional trailing argument comma.
The repeat has the same scientific scope and limitations as the first run.
