# Fitted RMSF non-rigid amplitude comparison

Declared before running this comparison, following the earlier rigid-frame
observation and source investigation. Use the accompanying six-atom compact
synthetic fixture, three bonded pairs, equal masses and a 20 Å cubic cell. The
first frame is the common reference. Subsequent frames alternate a small rigid
translation and move only the final atom along z according to the declared
five-frame coefficient cycle. Test 2, 5 and 20 frames for each peak displacement
of 0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2 and 1e-1 Å.

Write each trajectory as nine-decimal-nm G96, convert it to double-precision
TRR with the pinned GROMACS build, and round-trip it to G96 to verify the
positions, frame count and order. Feed Gumol and an independently implemented
NumPy SVD fit the decoded positions actually used to make the TRR, with the
same reference and all six fit/analysis atoms. The assembly is entirely within
the box and no component crosses a boundary. Confirm nondegenerate fitting and
that the declared motion survives serialization; RMSF is in Å.

Capture GROMACS's pre-format fitted RMSF values at its pinned output call site,
and separately retain its ordinary four-decimal-nm text output. Compare traced
and untraced text files byte for byte. Compare finite per-atom results with the
independent centered-difference RMSF; report absolute error and relative error
where the reference exceeds 1e-12 Å. Define relative error above 1% as a
diagnostic discrepancy, not a study threshold. Non-finite output is always a
discrepancy. Do not infer that printed zero implies exact zero. Report each
amplitude/count condition, not a universal threshold: numerical cancellation
depends on coordinates, fit, frame count and implementation. Preserve full
precision and treat NaNs explicitly in JSON.

Record inputs, outputs, binary and source hashes, commands and versions. Record
Gumol's comparison using an absolute tolerance of 1e-8 Å; investigate rather
than silently adjust it if exceeded. A GROMACS discrepancy is an observation,
not a reason to exclude an input or alter the reference. These are static
synthetic frames, not dynamics or validation of any study model.
