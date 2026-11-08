# Reference output phase and projection-aligned exploration

**Result: first-step coordinate phase identified for the tested GROMACS path;
pressure coupling remains unvalidated.** The pinned GROMACS 2024.5 run reports
the modular velocity-Verlet simulator and SETTLE. Its [upstream integration
sequence](https://github.com/gromacs/gromacs/blob/v2024.5/src/gromacs/modularsimulator/modularsimulator.cpp#L144-L195)
places the state-save element after the velocity constraint, followed by the
position update and position constraint and then first-order pressure coupling.
The [state element](https://github.com/gromacs/gromacs/blob/v2024.5/src/gromacs/modularsimulator/statepropagatordata.cpp#L401-L449)
saves a copy on output steps. This is the specific non-Trotter velocity-Verlet
path used here, not a statement about all GROMACS integrators or couplers.
The conda binary is identified by hash and version; this audit did not verify
that its build source is byte-for-byte identical to the upstream tag.

In the [moving-water pressure-on/off investigation](BAROSTAT_OUTPUT_PHASE_PROTOCOL.md),
all 142 checks passed at 1 and 2 fs using the pinned double-precision binary.
At the first saved step, pressure-on coordinates agree with the corresponding
pressure-off coordinates multiplied by the measured per-axis box scale to
`1.07e-13 Å` per component. Pressure-off constraints remain satisfied; at
least one pressure-on saved distance differs from its target by over `1e-5 Å`.
The finite trajectories and input, executable and library hashes are in the
[machine result](barostat-output-phase-reference.json). This establishes the
observed coordinate phase for these controlled first steps; it does not prove
the phases of reference forces or pressure. Each pressure-on preprocess allowed
only the documented Berendsen ensemble warning, not a production approval.

Two setup attempts produced no comparison result. First, preprocessing warned
that the coordinate file used OW/HW1/HW2 while the topology used O/H1/H2; the
coordinate names were corrected without changing positions or velocities.
Second, the pressure-off energy file had no box-energy terms; the harness was
changed to read box dimensions directly from each TRR frame with `gmx traj
-ob`. Neither tolerances nor physical settings changed. Temporary run outputs
are identified by the machine record and are not repository artifacts.

In a separate [post-hoc exploration](BAROSTAT_PROJECTED_FRAME_PROTOCOL.md), an
independent dense solver projects each saved GROMACS frame from the earlier
failed water comparison before comparing it to the archived Gumol candidate.
The maximum coordinate errors become `1.05e-8 Å` and `2.10e-8 Å` at 1 and
2 fs, versus the original raw errors `1.89e-4 Å` and `3.78e-4 Å`. The full
[derived-state result](barostat-projected-frame-exploration.json) records each
frame and input hash. Its threshold was applied after observing the failure,
and the projection is not proof of an equivalent internal force or pressure
state. The original failed comparison is unchanged and the candidate remains
withdrawn.

**Next pressure convention to investigate:** specify the kinetic, physical
force and position-constraint virial contributions at the exact GROMACS
feedback evaluation, including its constraint projection and cell time
levels. Test this independently with force-driven and moving fixtures, then
with a prospective held-out trajectory and a clearly defined output phase.
Do not connect a candidate virial to a production barostat until those checks
pass, including thermostat interaction and membrane tests.
