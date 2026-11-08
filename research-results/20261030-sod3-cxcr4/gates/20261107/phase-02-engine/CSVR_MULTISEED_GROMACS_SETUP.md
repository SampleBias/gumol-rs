# Reference setup note

After the prospective comparison protocol was written, a single-seed setup run
confirmed GROMACS reports ten degrees of freedom and exactly one warning: COM
removal is disabled. That warning is expected from the protocol's deliberate
`comm-mode = none` choice and will be recorded for every seed. The kinetic
energy extraction reports kJ/mol; the comparison converts it to K/(kBT).
The setup used the same seed 17 and input settings as the planned comparison;
it is an exploratory observation, not a held-out result. No acceptance limits
were changed. Its logs and output were retained temporarily in
`/tmp/gumol-csvr-gmx-setup`, subject to normal temporary-file cleanup.
