# Paired variable-cell constraint-pressure investigation

Use the previously studied moving SETTLE/Lennard-Jones water and solute
topology and coordinate files, including their nonzero velocities and O–X
force. Run pinned double-precision GROMACS 2024.5 for one step at 1 and 2 fs,
once without pressure coupling and once with semi-isotropic Berendsen coupling
(150/75 bar, compressibilities `0.005 bar⁻¹`, 1.25 ps time constant). Disable
the thermostat and center-of-mass removal. Record full-precision positions,
velocities, forces, box and all nine pressure components. Require matching
initial states, nonzero physical force and motion, nontrivial scale and
pressure-on first saved positions equal the matching pressure-off positions
multiplied by the measured scale within `1e-7 Å` per component.

The previously observed force-free dimer suggested a post-hoc hypothesis:
twice the position-projection impulse virial divided by volume may approximate
the pressure difference caused by scaling. Test that hypothesis prospectively
on this force-driven, moving reused fixture. Independently project the scaled
reference positions back onto the three water distances using the unscaled
first-frame directions and a dense mass-weighted solver. Use twice the
resulting position-impulse virial divided by the scaled volume as the predicted
pressure-on minus pressure-off tensor. Compare all nine tensor components to
the actual matched-timestamp pressure difference with an investigation limit
of `0.005 bar`. Record the raw position and pressure data and the predicted
and measured differences; ensure omitting the candidate signal changes a
component by more than `0.01 bar`.

This is a diagnostic paired difference, not a full barostat pressure formula.
It deliberately isolates one output timestamp on a reused fixture and the
two runs can differ in other force and velocity terms. A pass cannot establish
long-term pressure feedback, a matching reference pressure time level, a
thermostat, membrane behavior or study readiness. A failure is retained, and
does not change limits or justify modifying production pressure coupling.
