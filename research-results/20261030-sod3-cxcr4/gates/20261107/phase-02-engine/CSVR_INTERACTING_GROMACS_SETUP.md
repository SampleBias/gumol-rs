# Interacting CSVR reference setup

After the prospective protocol was written, a seed-17 setup trajectory was
run to check the GROMACS configuration and energy extraction. It reported 10
degrees of freedom, the requested fixed 0.9 nm list and shifted potential. It
emitted the expected disabled-COM warning and one note that the automatic
pressure-buffer tolerance is ignored when the buffer is explicitly fixed. The
energy output orders LJ (SR) before kinetic energy even when requested in the
opposite order; the validator checks both legends before interpreting columns.
The seed-17 run is exploratory, not held out. No acceptance limits changed.
Temporary setup artifacts are in `/tmp/gumol-csvr-interacting-setup` and may be
removed by normal temporary-file cleanup.
