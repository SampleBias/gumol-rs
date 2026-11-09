# Refined molecular-pressure reference follow-up

The integrated-reference follow-up passed three of four 1,000-step cases.
The remaining cell-1, 2 fs case first exceeded the 1e-5 kJ/mol/nm force
limit at step 802, reaching 1.151e-5; all saved bond errors passed. Preserve
that failure and all earlier records.

Investigate whether the pressure estimator's finite-difference error affects
the accumulated trajectory. Repeat the same four cases, physical inputs and
unchanged comparison limits. Replace the reference feedback pressure with a
central finite difference of the *OpenMM potential energy*, using an
axis-specific molecular-centroid cell deformation of ±1e-5 and OpenMM
Reference energy evaluations; add the independently calculated molecular
center-of-mass kinetic term. At the same saved states also record OpenMM's
built-in anisotropic barostat pressure and compare it with the refined
pressure. Restore the exact input positions and cell after every energy
probe; check restoration. Use the same integrated OpenMM constraint sequence
and exact 0.109 nm targets as the prior follow-up. No tolerance is relaxed.

The refined reference must still pass each original trajectory and geometry
criterion, and OpenMM built-in and refined pressure must differ by less than
0.005 bar at every step. Record both pressure differences and retained
failures. This is a diagnostic after observing the prior result, not an
untouched confirmatory study, independent validation of the barostat law,
thermostat, membrane or production ensemble.
