# GROMACS reference runtime follow-up

The first pressure comparison did not reach trajectories: all four GROMACS
preprocessing attempts failed because the retained installation lacks
`residuetypes.dat`. Preserve that report and the original validator unchanged.
For the next attempt use a separate validator and output. Supply a minimal,
explicit synthetic residue classification file in each temporary case:

```
BRN Other
SLT Other
```

These are the only two synthetic residue names in the fixture. The file is
not a force field or a replacement for the full GROMACS data distribution.
Its two-column residue/type syntax follows the upstream
[GROMACS residue classification file](https://github.com/gromacs/gromacs/blob/main/share/top/residuetypes.dat).
Record its exact contents and hash. Retain the same geometry, topology,
thermostat-free settings, criteria and reference software. No production
application configuration is selected by this runtime correction.
