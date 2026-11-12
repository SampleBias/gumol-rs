# Fresh POPC and WALP pressure checks

The [prospective protocol](fresh-membrane-pressure-protocol-v1.json) compares
the native molecular force-route pressure with independently reconstructed
OpenMM Reference calculations, using the prior tolerances, two PME meshes and
two strain sizes. It retains both raw reference pressure and the explicitly
calculated dispersion-convention adjustment from the earlier audit. The
original failed pressure comparisons remain in the
[recovery assessment](RECOVERY_20261111_ASSESSMENT.md).

The POPC input is the final state from the 1 ps published-frame Gumol pilot.
The WALP input was produced by taking a prior saved 2 ps heating frame through
constrained setup and ten new 1 fs fixed-cell NVE steps. The heating frame does
not contain the full integrator state, so this is a new continuation, not an
exact restart. These states are related to earlier investigations; neither
has been established to be structurally equilibrated.

| System | Adjusted pressure components | Maximum adjusted difference | Approximate unadjusted offset | Force, geometry and mesh screens |
| --- | --- | ---: | ---: | --- |
| POPC | 3 of 3 pass | 0.01605 bar | 170.2 bar | Pass |
| WALP23/POPC | 3 of 3 pass | 0.01755 bar | 153.0 bar | Pass |

Each WALP fresh-state step checked all 24,867 constraints; the maximum relative
error was `1.0e-10`. The pressure protocol also checks each captured state
before and after its diagnostic step. The unadjusted offsets remain real
differences between the recorded pressure conventions; applying the analytic
adjustment does not reverse the earlier failed comparison or establish the
thermodynamic pressure of an unshifted cutoff. A single instantaneous pressure
is not an equilibrium average. OpenMM uses the same converted POPC parameter
ingredient; its WALP system is separately assembled with the peptide XML and
atom map. This comparison is independent of the native force and pressure
implementation, but is not an independent POPC topology conversion audit.

The fresh-state pressure manifest SHA-256 is
`08b6dc991ad98e64e7e8121e27ce059277580ba4aca78e485c27675cfd367b41`.
Its generated inputs, source snapshots, outputs and reference files are
retained under the ignored `dev_archive/generated/phase2-recovery-20261110/`
directory.

The separate [short pressure-coupled control](fresh-membrane-pressure-control-v1.json)
uses eight semi-isotropic molecular Metropolis trials per fresh state, with
independent checks of force, energy change, proposal weight and decision on
the native trial configurations. Both systems passed the frozen numerical and
coverage screens: each had seven accepted and one rejected proposal, with
both lateral and normal moves represented. Across all 16 trials, every
independent decision matched, all force components and reference mesh screens
passed, the maximum energy-change error was `0.000173 kJ/mol`, and the
maximum dimensionless acceptance-cost error was `0.0000685`, below the
`0.001` limit. Per-step native constraints passed for both systems.

The control manifest SHA-256 is
`3fb1a41f5f4361d8413881bd1c37fdb4a98ed46b554f086bffbe3ade69a4faa7`.
All 32 fresh-pressure and 56 control output hashes matched. It is a conditional
trial comparison, not an independently matched trajectory, a legacy-barostat
repair or NPT ensemble acceptance.
