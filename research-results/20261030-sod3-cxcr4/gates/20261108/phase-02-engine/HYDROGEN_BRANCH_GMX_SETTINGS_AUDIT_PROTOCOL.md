# Processed-settings verification repeat

The runtime-corrected pressure comparison reports passing numerical checks,
but its first validator checked only a subset of the processed GROMACS
settings. Preserve that result and do not present it as verification of all
settings required by the original protocol. Use a separate validator and
report to check every relevant processed setting, including timestep, step
count, cutoff and list settings, electrostatics and dispersion modes,
constraint algorithm and LINCS parameters, pressure targets, compression,
coupling frequency and time, thermostat, COM, continuation, PBC, and output
cadence. Check numeric values numerically, not by display formatting. Reject
missing, duplicated or unexpected entries. Preserve the synthetic residue
classification and all other physics and comparison limits. Retain the full
processed settings as well as their hash so the audit is reviewable.

Rerun all four cases and record every mismatch. A pass is limited to this
small synthetic pressure comparison and does not imply acceptable postscale
constraint errors or validate a production NPT ensemble.
