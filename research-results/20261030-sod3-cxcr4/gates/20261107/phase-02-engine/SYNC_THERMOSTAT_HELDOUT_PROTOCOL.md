# Bounded thermostat: second moving geometry and 100-step reference

After the bounded repeat on the original water fixture, test the explicit
bounded prototype on the previously generated `scaled-force-heldout.gro`
water/LJ geometry and velocities. That geometry was used in earlier pressure
investigations but has not been used to select or tune the thermostat bound;
it is held out for this thermostat comparison, not independent of the wider
development work. Use the same topology, 3 nm box, 110/90 bar pressure
targets, `0.003 bar⁻¹` compressibility, 1.3 ps barostat time, 300 K Berendsen
target and 0.5 ps thermostat time as the preceding test. Use 100 steps at 1
and 2 fs and sample every tenth step, including initial and final frames.

Before the thermostatted comparison, independently run and record the same
fixture without temperature coupling in both Gumol and pinned GROMACS; require
the same bounds and verify nonzero force, motion, constraint impulses and
scaling. Then compare the bounded thermostatted Gumol sequence with pinned
GROMACS using matching saved positions, velocities, forces, box and all nine
absolute pressure components. Require `1e-5 Å` for positions and box,
`1e-6 Å/fs` for velocities, `1e-5 kJ/mol/nm` for forces and `0.005 bar` for
pressure. Verify frame identities and all intermediate Gumol states; require
the thermostat to change at least one reference velocity by `1e-5 nm/ps`
relative to the no-thermostat reference. Preserve every failure and input,
source and binary hash, and do not change these limits after observation.

Permit the same diagnostic-only Berendsen-barostat and disabled-center-of-mass
warnings for the control; permit the Berendsen-thermostat warning as a third
warning for the thermostatted run. Reject every other warning. These short,
synthetic tests do not validate canonical sampling, a production thermostat,
a membrane, the study systems or the completed application.
