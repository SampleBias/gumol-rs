# Constraint-order candidate: bounded full-membrane checks

Use the isolated sorted-constraint candidate and the previously checked full
POPC and WALP fresh states. Verify the saved topology, coordinate, frame,
reference and retained baseline hashes before starting; record source,
binary, Python/OpenMM versions, seed and settings. Preserve failures and use
a new output directory. Do not change the main engine.

1. Re-run the original [eight-step conditional pressure protocol](fresh-membrane-pressure-control-v1.json)
   on each system at 1 fs. Preserve its exact CSVR, semi-isotropic molecular
   Monte Carlo settings, per-step constraint guard, two independent OpenMM
   reference meshes, original component/energy/cost limits and decision and
   lateral/normal proposal coverage. Reference calculations evaluate the
   candidate's actual saved states; they do not independently propagate MD.
2. Capture an uninterrupted eight-step candidate trajectory using the matching
   native trajectory example and compare forces, states, trial schedule,
   decisions, energy changes and costs to the retained historical trajectory
   with the [existing numerical limits](ewald-chunk-candidate-v1.json).
   A changed trajectory or decision is a failed comparison, not a reason to
   relax limits after observation.
3. Run the existing candidate split-checkpoint example, splitting after the
   fifth trial, and compare each saved state to the **candidate uninterrupted**
   trajectory using the [original restart limits](npt-restart-membrane-validation-v2.json).
   Require the fifth candidate trial to be rejected, all eight saved states
   to be present, unchanged constraint counts and the per-step geometry
   bound. This exercises the same rejected-proposal split as the original;
   accepted-proposal and other split timings remain separate tests.

Use one CPU worker at a time and the original 6 GiB child address-space and
wall limits: 300 s per conditional native run, 1,800 s per mesh reference and
600 s per uninterrupted or restart run. If a limit, numerical check, source
pin, completeness or coverage condition fails, retain it and do not declare
the affected check passed. These are short full-system engineering controls,
not membrane equilibration, long-time restart or NPT/ensemble acceptance.
