# Revised Ewald resource probe

Before running this probe, use the retained revised candidate and the previously
checked 8,273-atom POPC perturbation 13061, verifying their hashes against the
existing related-state report. Run the same static diagnostic twice, separately
and sequentially, with requested accuracy `1e-5`, `RAYON_NUM_THREADS=1`, and
the same input and executable. Cap each process at 60 seconds and 1.5 GiB of
virtual address space. Record each process's elapsed wall time and Linux
`wait4` peak resident set, exit status, selected parameters, output hashes,
host and input hashes. Require successful exit, finite complete output,
`kmax=43`, exact agreement with the prior recorded stdout hash, peak resident
set below 512 MiB and elapsed time below 60 seconds for both runs.

The limits are engineering smoke-test limits chosen for this probe, not
production budgets. The virtual-memory cap is a safety boundary, not an RSS
measurement. A timeout, allocation failure, missing input or output mismatch
is a failure, not a pass. No claims about force accuracy follow from an output
hash alone. The probe uses a reused synthetic cropped membrane and a single
host; it does not establish performance scaling, aggregate job memory,
pressure-coupled performance, or study readiness. Keep original observations.
