# Post-hoc audit of legacy barostat scale alignment

This is a retrospective audit of the existing failed
`barostat-time-sync-reference.json`, selected after inspecting its results;
it is not a new prospective reference test. For each original 1/2 fs and
isotropic/semi-isotropic force-free constrained-dimer case, read the saved
reference and Gumol trace. Report the first applied Gumol scale, its pending
next scale and the first reference box ratio. Then, solely as a diagnostic,
compare Gumol frames 2 and 3 with reference frames 1 and 2. These are different
physical times and must never be represented as a valid matched-time
comparison. Report maximum cell, position and pressure differences using the
original investigation limits (1e-6 Å, 1e-5 Å, 0.005 bar), without changing
the original failure or interpreting any individual match as success.

The audit asks whether a one-step index shift alone makes this reused dataset
meet those original limits; it cannot establish a production repair, identify
a unique cause of the mismatch, or validate a pressure convention. Retain the
input and auditor hashes and reject malformed/non-finite traces. All original
reference and Gumol samples remain unchanged.
