# POPC GROMACS residue-type setup follow-up

The [original attempt](popc-source-gromacs-reference.json) stopped before
force evaluation because the retained GROMACS executable could not locate its
`residuetypes.dat` runtime data. Repeat the same [protocol](POPC_SOURCE_GROMACS_REFERENCE_PROTOCOL.md)
and limits with a minimal, explicitly recorded local file classifying the
source residue names `PA`, `PC` and `OL` as `Other` and `WAT` as `Water`.
These classifications affect default groups; they do not define force-field
parameters. Retain the original failed setup and its source.
