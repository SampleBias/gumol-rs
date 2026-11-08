# Feedback and scale order across interacting periodic dimers and two cells

**Result: the positive-control sequence met the declared limits in all four
cell/timestep cases.** The other three combinations exceeded the position,
box and force limits in every case. This repeats the earlier factorial
observation on a newly specified assembly; it does not validate a correction
to the legacy barostat.

The [protocol](BAROSTAT_FACTORIAL_MULTICELL_PROTOCOL.md) specifies two
interacting constrained dimers, each initially straddling a periodic boundary,
in two orthorhombic cells. Their minimum-image relative geometry and velocities
are the same across cells. Fresh pinned double-precision GROMACS trajectories
were compared with four temporary experimental arms every step for 40 steps
at 1 and 2 fs. The [machine record](barostat-factorial-multicell-reference.json)
contains aggregate comparison errors and counts, initial paired pressure
terms, crossings, settings, commands and input hashes. Its top-level `passed`
means the positive controls and declared sensitivity/volume checks passed;
the other arms were perturbations and did not pass.

| Impulse feedback | Scale order | Worst position error, nm | Worst cell error, nm | Worst force error, kJ/mol/nm |
| --- | --- | ---: | ---: | ---: |
| Off | Before drift/projection | `7.12e-5` | `7.21e-5` | `1.47e-4` |
| Off | After drift/projection | `7.23e-5` | `7.21e-5` | `1.51e-4` |
| On | Before drift/projection | `7.09e-5` | `7.15e-5` | `1.46e-4` |
| On | After drift/projection | `1.22e-8` | `1.22e-8` | `2.54e-8` |
| Comparison limit | | `1e-6` | `1e-6` | `1e-5` |

The positive control passed 1,968 component checks in each of the four cases,
including absolute pressure and velocities. Across those cases its largest
pressure difference was `6.14e-5 bar` against the `0.005 bar` limit. Both
engines observed the C1 x and C2 y crossings at steps 11 and 14 for 1 fs,
and steps 6 and 7 for 2 fs. Fractional-coordinate cadence and ambiguity
checks passed; they cannot exclude excursions between saved steps.

For the matched initial geometry at 1 fs, the maximum pressure-feedback
change from the candidate impulse was approximately `0.00342 bar` in the
`39.168 nm³` cell and `0.00234 bar` in the `57.12 nm³` cell. The paired
Gumol calculation matched twice the provisional impulse virial divided by
volume within `1e-8 bar` per tensor component. The corresponding
volume-scaled contributions matched between cells within the prescribed
`1e-5 bar nm³` guard. This checks the implemented formula and the controlled
volume relationship; it is not an independent decomposition of the GROMACS
pressure tensor. The complete positive-control pressure tensor was separately
compared with GROMACS at each timestamp.

The four switches use the prior [temporary diagnostic patch](barostat-factorial-experimental.patch),
including its provisional-drift convention. They do not directly reproduce
all details of the legacy integrator, and later differences can interact as
trajectories diverge. The [generator](../../../generate_phase02_factorial_multicell.py)
and [temporary example](barostat-factorial-multicell-example.rs.txt) define
the new inputs and cases. Full raw trajectories and logs are in temporary
storage; the tracked record holds their hashes and aggregate results.

These tests do not establish production pressure coupling, CSVR sampling,
POPC or WALP23 behavior, actual study-system agreement or independent
validation of the completed application. Reviewer selection remains deferred.
