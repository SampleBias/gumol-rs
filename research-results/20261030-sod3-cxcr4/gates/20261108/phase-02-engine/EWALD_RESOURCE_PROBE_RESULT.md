# Revised Ewald bounded resource probe

**Result: bounded resource measurements completed; the original probe failed
its exact-output condition.** These are development observations on one
previously studied 8,273-atom cropped POPC state, not a production budget or
scientific validation. The candidate remains research-only.

The [prospective protocol](EWALD_RESOURCE_PROBE_PROTOCOL.md) required two
single-thread runs to complete within 60 seconds, under 512 MiB peak resident
set and a 1.5 GiB virtual-address cap, and reproduce the prior stdout hash.
Both completed successfully at `kmax=43`: 26.61 and 27.46 seconds, with
353.7 and 354.9 MiB peak RSS, respectively. However, their stdout hashes
differed from the prior hash and from each other, so the protocol **failed**.
Full stdout from those two attempts was not retained; their measured hashes,
stderr and resource details are preserved in the
[initial report](ewald-revised-resource-probe.json). Do not interpret the
resource bounds alone as a pass of the complete protocol.

A separately specified [follow-up](EWALD_RESOURCE_FOLLOWUP_PROTOCOL.md)
compared another run's complete numerical output against the hash-verified
earlier output and OpenMM Reference. It completed in 26.86 seconds and
356.2 MiB RSS. The largest absolute differences from the earlier Gumol output
were `7.13e-10 kJ/mol` in energy and `9.01e-12 kJ/mol/nm` per force
component, within the predeclared follow-up limits. Against the retained
OpenMM forces, no component exceeded the earlier related-state threshold.
The [follow-up report](ewald-revised-resource-followup.json) records the
measurements and pins. This passing numerical comparison does not reverse the
original exact-hash failure, whose cause remains undetermined; it also cannot
recover the unretained initial arrays.

The RSS figures are per-process Linux `wait4` high-water marks, not total job
or GPU memory. The address-space limit constrains virtual memory and does not
measure peak RSS. Runs can be affected by other activity on the machine; the
numbers are not controlled benchmarks or estimates for larger systems,
different geometries, multiple processes, pressure trajectories, or GPUs. The
retained executable and inputs live under the git-ignored
`dev_archive/generated/ewald-revised-rule-20261108/`; their hashes are in the
reports, but their availability is required for reproduction. No production
defaults or force calculation were changed.

Next work includes resource scaling with independently prepared systems,
charged configurations and virial checks, and investigation of non-bitwise
reproducibility where a workflow requires exact outputs. Pressure coupling,
membrane acceptance and the broader Phase 2 gates remain open.
