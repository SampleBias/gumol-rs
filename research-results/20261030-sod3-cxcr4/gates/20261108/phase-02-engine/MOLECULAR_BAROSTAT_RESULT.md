# Geometry-preserving molecular barostat investigation

**A new opt-in experimental molecular-scaling path passes the targeted
synthetic pressure, geometry and thermostat-timing checks.** The original
atomic-scaling path and its default remain unchanged. This is a candidate
for further validation, not a production ensemble or study configuration.

The candidate reconstructs bonded molecules in the current orthorhombic cell,
uses center-of-mass kinetic stress and a molecular virial for diagonal
pressure feedback, and translates each whole molecule with its geometric
centroid when the cell scales. This keeps internal molecular geometry intact.
It rejects ambiguous, inconsistent, disconnected and invalid periodic
geometry. An optional saved-constraint monitor can check the result. The
nearest-image interpretation of bonds is an input assumption; this code does
not prove the physical bond image or validate individual force-field virials.
Errors invalidate the experimental step but do not roll back partial changes.

## Independent static pressure

The [static protocol](MOLECULAR_PRESSURE_REFERENCE_PROTOCOL.md) compared
three oriented interacting hydrogen-branch configurations with OpenMM
Reference's molecular-pressure calculation. The
[static report](molecular-pressure-reference.json) passed all cases: the
largest diagonal difference from OpenMM was 4.02e-6 bar, the independent
finite-difference checks passed, and whole-molecule periodic translations
were invariant within the stated limit. The atomic-pressure negative control
differed by at least 0.0106 bar. OpenMM's documented molecular pressure and
centroid-scaling convention is described in its [theory guide](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html#montecarlobarostat).

## Trajectory comparisons and preserved failures

The first [1,000-step candidate comparison](molecular-barostat-candidate.json)
failed all four cases, although bond geometry passed. A separately specified
[matched-stage investigation](molecular-drift-stage.json) showed that the
standalone OpenMM position projection used by that harness did not generally
match Gumol's integrated projection; the OpenMM integrated projection
matched all 24 sampled stages within 1e-9 nm. The follow-up used OpenMM
integrated projection and the exact candidate target. Its
[comparison](molecular-integrated-reference.json) passed three cases; in the
fourth, force error reached 1.151e-5 kJ/mol/nm against a 1e-5 limit.

A separately specified [refined pressure follow-up](MOLECULAR_REFINED_PRESSURE_PROTOCOL.md)
used OpenMM energy differences at ±1e-5 molecular strain and retained the
same physical settings and limits. Its [report](molecular-refined-pressure.json)
passed all four 1,000-step cases. Across all steps, maximum component errors
were 9.88e-11 nm position, 8.15e-10 nm/ps velocity, 8.41e-8 kJ/mol/nm force,
1.26e-11 nm cell, 2.56e-8 bar pressure and 1.09e-11 nm bond length. OpenMM's
built-in pressure and the refined reference differed by up to 1.68e-4 bar.
This supports the explanation that pressure finite-difference error affected
the strict force comparison, but does not replace the earlier failures or
make this a prospective, untouched confirmation.

With the molecular mode disabled, the previous GROMACS comparison was
[repeated](hydrogen-branch-gmx-after-molecular-mode.json) and all four cases
passed their pressure and trajectory limits. Its 2 fs postscale geometry
problem remains in that default path.

## Thermostat and longer trajectories

The [3,000-step protocol](MOLECULAR_THERMOSTAT_LONG_PROTOCOL.md) added the
reference-bounded Berendsen thermostat in two cells at 1 and 2 fs. All four
cases passed every-step comparison with independently evaluated OpenMM
forces, integrated constraints and refined molecular pressure, plus an
independent temperature/thermostat calculation. The
[report](molecular-thermostat-long.json) records maximum errors of 2.42e-10 nm
position, 1.88e-9 nm/ps velocity, 1.70e-7 kJ/mol/nm force, 2.20e-8 bar
pressure, 3.65e-8 K temperature and 1.09e-11 nm bond length. The cases last
3 or 6 ps, use diagnostic 6 K and weak pressure settings, and remain far from
the force cutoff in the sampled steps. Both Berendsen couplings are diagnostic
and do not establish the correct equilibrium NPT distribution.

## Limits and verification

The reference uses OpenMM forces, pressure and constraint operations but the
same explicitly specified deterministic pressure feedback and thermostat
formula as the candidate; agreement does not independently establish those
coupling laws or ensemble sampling. No realistic force field, reciprocal
electrostatics, GPU, POPC, WALP23, triclinic geometry or study system was
validated here. The candidate requires separate resource, restart, input and
larger-system checks; it is not wired into the normal production CLI.

Unit tests cover periodic molecular imaging, monatomic groups, ambiguous
and inconsistent cycles, disconnected molecules, kinetic stress, molecular
pressure derivatives, thermostat factors and reference state restoration.
The complete `gumol-sim` library suite passed 260 tests with one ignored;
workspace CPU Clippy and `cargo fmt --check` passed with warnings. The
CPU release integration suite also passed; its GPU-feature tests ran zero
tests and are not evidence of GPU execution.
