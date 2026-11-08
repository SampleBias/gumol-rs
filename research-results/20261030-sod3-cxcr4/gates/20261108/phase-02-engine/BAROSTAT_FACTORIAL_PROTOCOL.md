# Factorial constraint-feedback and coordinate-order investigation

Compare four temporary modifications of the existing synchronized experimental
sequence, with two binary factors:

1. Include or omit twice the pre-scaling position-projection impulse virial
   in saved-state pressure feedback. Physical and kinetic terms are unchanged.
2. Scale the cell and coordinates either after the drift and position
   projection (the existing prototype order), or before the same half-kick,
   drift and position projection (an experimental early-scale order).

For all four combinations, calculate the candidate projection impulse from
the same provisional unscaled drift; in the early-scale arm, restore the
saved system and project the actual scaled drift independently. This makes the
two switches separable at the first step. In later steps, their trajectories
diverge and effects can interact. The provisional calculation, cloned state,
and early-scale ordering are diagnostics, not a proposed production scheme.
Compare the initial feedback between ordering arms for each virial setting and
verify the first applied scales agree. Confirm a nonzero impulse contribution
and an observable separation of first-step coordinates between orders. Check
each recorded scale against its own consecutive cell lengths. Include the
existing late-scale/virial-on sequence as a positive control and the other
three combinations as perturbation arms.

Use a fresh GROMACS trajectory of the previously used moving SETTLE water and
Lennard-Jones probe, so this is not a held-out fixture. Use the pinned
double-precision 2024.5 build, 1 and 2 fs, 10 steps, semi-isotropic Berendsen
coupling at 110/90 bar, 0.003 bar^-1 compressibility, 1.3 ps coupling time,
and no thermostat, COM removal or dispersion correction. Save every step and
compare exactly matching timestamps. Verify the processed settings, constraint
algorithm, executable and input hashes, finite values, fixture identity,
nonzero motion and force, scaling and impulses.

Use the existing investigation limits: each position and cell length within
1e-6 nm, velocity within 1e-4 nm/ps, force within 1e-5 kJ/mol/nm, and
absolute pressure tensor within 0.005 bar. Pressure checks apply to the
late-scale/virial-on positive control; feedback of the other arms is also
recorded, but cannot be assumed to be the same pressure observable. Report
each arm's failures and maximum differences, plus first-step paired contrasts;
do not fit parameters or relax limits after inspecting results. Failure of the
positive control prevents interpreting perturbation outcomes as validation.
Even a pass would not validate production pressure coupling, stochastic
sampling, membranes, study systems or the completed application. Reviewer
selection remains deferred.
