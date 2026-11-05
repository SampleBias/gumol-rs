# Pressure and stress follow-up

Status: the angular tensor correction is implemented and tested. The separate
constraint-virial correction is **not integrated**, so constrained
pressure-coupled production remains blocked.

The input layer now rejects a Berendsen barostat combined with
`constraints = "hydrogen-bonds"` unless the input explicitly sets
`allow_uncorrected_constraint_pressure = true`. This is a diagnostic-only
override; it does not repair pressure. The Rust barostat API logs a warning
when this constraint policy is selected. Fixed-volume constrained runs can
still be used for their intended dynamics, but their reported pressure and
stress omit constraint forces as well.

## Bonded angular stress

The atomic virial previously omitted angles, proper and improper torsions, and
CMAP terms on the grounds that angular potentials do not change under uniform
scaling. Their scalar trace is zero under uniform scaling, but their tensor
components need not be zero under anisotropic strain. This matters for a
semi-isotropic membrane barostat.

`gumol-core/src/sys/compute.rs` now includes these force-derived atomic virial
tensor contributions. Each angle or torsion is unwrapped with the same
minimum-image bond vectors used by its geometry calculation. This affects the
reported stress tensor and pressure-coupled dynamics; it does not alter the
potential energy or particle forces. The rigid-molecule virial path is not
changed.

`tests/angular-virial.rs` checks angle, proper and improper torsion, and CMAP
components against central finite differences under each of nine strains, and
checks invariance under periodic atom-image changes. A five-atom unconstrained
reference with a harmonic angle and periodic torsion was evaluated with native
double-precision GROMACS 2024.5. Its input is `angular.top`, `angular.gro`,
and `angular.mdp`; `angular-reference.json` records their checksums and results.
The independent energy and all nine stress components are used in the
regression test. The test uses an absolute 2e-5 bar stress
tolerance to accommodate the engines' different physical conversion constants.
This is a small static check, not membrane validation.

## Continuous constraint-force prototype

`constraint_virial_prototype.py` independently solves the coupled instantaneous
distance-constraint acceleration equations for small orthorhombic diagnostic
systems, including supplied nonconstraint forces. It reports the constraint
virial and kinetic-plus-constraint pressure tensor. Its dense matrix is limited
to 128 constraints; it is not suitable for a membrane, does not include the
virial of other physical forces in the reported tensor, and is **not connected
to the engine**. It assumes positions and velocities already satisfy the
constraints. `test_constraint_virial_prototype.py` checks a rotating dimer,
a dimer with an external force, duplicate and invalid constraints, and an
independent three-site reference.

For the three-site reference, GROMACS `md-vv` and LINCS integrated a rotating,
isolated molecule with three coupled distance constraints and no external
forces. The initial-time tensor comparison used full-precision coordinates and
velocities, not rounded GRO output. The maximum component differences between
the continuous prototype and GROMACS were 5.27e-7, 4.86e-6 and 4.81e-5 bar
at 0.01, 0.1 and 1 fs, respectively. Details and tensors are in
`water-constraint-prototype.json`; the 0.1 fs input snapshot is retained in
`water-initial-snapshot.json`. These values were measured after constructing
the diagnostic and are not a prospective production acceptance criterion.

A second initial-time comparison used a constrained dimer acted on by a
harmonic bond to a third, unconstrained atom. After adding that bond's ordinary
virial to the prototype's kinetic-plus-constraint tensor, the maximum tensor
difference from GROMACS was 2.48e-7 bar (`forced-dimer-prototype.json`). This
checks one nonzero-force case; it does not cover a force-driven coupled water
or long-range forces.

At the 0.1 fs final step, the exported GROMACS velocities had a maximum
`|r · v|` of about 2.1e-8 nm²/ps, exceeding this prototype's 1e-8 diagnostic
threshold. At the 0.01 fs final step the prototype accepted the velocities,
but its tensor differed from the GROMACS output by approximately 9.1e-5 bar.
This highlights the unresolved velocity time level and finite-step convention;
the initial-time agreement does not justify inserting this continuous solver
into the barostat. Test force-driven coupled groups, SETTLE, periodic crossings,
timestep dependence, and the timing of
thermostat, constraints and barostat before integration. The model is not a
validated water force field or an equilibrated simulation.

To reproduce the three-site reference, use `water-constraints.{top,gro,mdp}`
with GROMACS 2024.5 double precision and extract the full system positions and
velocities with `gmx_d traj -ox/-ov -fp`, plus the nine pressure components
with `gmx_d energy -dp`. The MDP uses 0.01 fs; change only `dt` to 0.0001 and
0.001 ps for the other two comparisons. Feed the initial full-precision state
and zero external forces to the prototype. All trajectories and binary TPRs
are temporary and are not committed.

The forced-dimer input uses `forced-dimer.{top,gro}` with
`water-constraints.mdp`. Its physical bond force and ordinary virial must be
included separately from the constraint contribution, as recorded in
`forced-dimer-prototype.json`.

## Component-wise diagnostic

`constraint_virial_components.py` partitions the constraint graph into
connected components, solves each with the same condition-checked dense
reference, and combines their virials with the kinetic tensor of **all** atoms,
including unconstrained atoms. It supports more than 128 constraints overall,
but rejects any single component with more than 128 constraints. It is a
research diagnostic, not an engine implementation: it still assumes an
orthorhombic box and constraint-consistent velocities, reports no nonconstraint
virial and does not resolve finite-step integration or barostat timing.

`test_constraint_virial_components.py` compares against the original dense
reference for coupled water, a force-driven coupled water, and disconnected
dimers plus a free atom; it also checks the existing GROMACS water result,
periodic-image and constraint-order invariance, duplicate rejection and the
component size limit. In a synthetic scale check on this machine, 10,800
copies of the same three-site snapshot (32,400 atoms and 32,400 constraints)
were evaluated as 10,800 independent components in approximately 2.45 seconds;
the maximum reported linear residual was zero at displayed precision. The
copies occupy overlapping positions and have no interactions: this tests
algorithmic grouping only, not a physical membrane or production performance.
No trajectories were generated and the engine's pressure remains uncorrected.

## Discrete position and velocity impulses

`constraint_step_impulses.py` is an independent one-step, dense SHAKE/RATTLE
experiment. It calculates a position-projection impulse and a final
velocity-projection impulse separately, with their virial contributions
weighted over the step. The caller must supply the nonconstraint forces at
both ends. The experiment holds the orthorhombic cell fixed, assumes a
constraint-consistent starting state, and excludes thermostats and barostats.
It is not connected to the engine. `test_constraint_step_impulses.py` checks
an analytic rotating dimer, a constant-force dimer, coupled water constraints,
and periodic-image/order invariance.

`compare_constraint_step_references.py` explores one convention: combine the
candidate step-averaged constraint virial with the mean endpoint kinetic
tensor, then compare with the arithmetic mean of the saved GROMACS endpoint
pressure tensors for the isolated three-site system. At 0.01, 0.1 and 1 fs,
the maximum differences were approximately 4.50e-5, 4.07e-5 and 7.94e-5 bar,
respectively (`constraint-step-comparison.json`). These numbers are **not a
validation result or acceptance criterion**: the equivalence of the reported
GROMACS endpoint times and this step-average convention has not been
established, the constraint algorithms differ, and the comparison is not
monotonic in timestep. The 0.1 fs input snapshot is reused as the initial
condition for all three comparisons. Resolve the pressure time levels and
measure against synchronized states and impulses before using this expression
in either barostat; include cell scaling and thermostat behavior in subsequent
tests. Constrained pressure-coupled production remains blocked.

## Synchronized trajectory comparison

`compare_synchronized_constraint_pressure.py` runs double-precision GROMACS
on the same isolated force-free three-site system, extracts coordinates,
velocities and pressure at each saved time, and compares the pressure tensor
with the continuous diagnostic at that frame. The extracted velocities are
first projected onto the coupled constraints; the projection magnitude is
reported, and the comparison is therefore not a claim that both engines use
the same raw velocity time level. GROMACS's only preprocessing warning is
allowed explicitly because this isolated diagnostic deliberately leaves
center-of-mass removal off; any different warning aborts the script.

For identical 0.2 ps simulated durations, the 0.1 fs run exported 2,001
frames and the 1 fs run exported 201 frames. The largest component differences
were 1.17e-4 and 1.57e-4 bar respectively; the maximum velocity projection
components were 6.74e-8 and 6.74e-7 nm/ps. Exact values, input hashes and
launcher and actual binary hashes are in `synchronized-pressure-comparison.json`.
An exploratory comparison of integer frame offsets −2 through +2 gave the
smallest tensor-component RMS difference at zero offset for both timesteps;
this does not resolve possible half-step timing or establish equivalence of
the discrete and continuous estimators.
These runs have neither physical nonconstraint forces nor pressure coupling,
and the pressure conventions have not been reconciled. They provide further
diagnostic evidence, not a prespecified production pass. The current study
gate remains open.

To reproduce with the locally installed GROMACS and a new temporary directory:

```bash
python compare_synchronized_constraint_pressure.py \
  --gmx /home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin/gmx_d \
  --output-dir /tmp/NEW-CONSTRAINT-COMPARISON --duration-ps 0.2
```

## External-force SETTLE check

The prespecified `SETTLE_FORCE_PROTOCOL.md` defines a synthetic, rigid
three-site water interacting with a fourth particle through an explicit
Lennard-Jones force. `validate_settle_lj_reference.py` ran it with
double-precision GROMACS 2024.5 and checked the output log for SETTLE. The
initial-frame energy, force and pressure differences were 2.64e-13 kJ/mol,
1.12e-13 kJ/mol/nm and 6.25e-6 bar, respectively; all fell below the
investigation triggers stated before the run. `settle-lj-reference.json`
contains the input state, tensor, thresholds and hashes.

`tests/constraint-pressure-reference.rs` builds the same static configuration
in Gumol. Its LJ energy and forces match the GROMACS reference, and adding the
independently calculated continuous constraint virial to Gumol's uncorrected
stress reproduces that initial GROMACS tensor within 2e-5 bar. The test also
checks that the uncorrected tensor differs materially from the reference. It
does not implement a pressure correction.

A separate test in the same Rust integration fixture runs one 0.1 fs Gumol
velocity-Verlet step with water constraints and the LJ force. Against the
GROMACS SETTLE final frame, the observed maximum coordinate and velocity
component differences were 8.35e-14 Å and 1.08e-12 Å/fs on this host. Both
were below the investigation triggers recorded before the comparison in
`SETTLE_DYNAMICS_PROTOCOL.md`. This is a single synthetic step, not validation
of long-term drift, 2 fs production, electrostatics or pressure coupling.
The result, source and test-binary hashes, and Rust version are in
`settle-gumol-dynamics.json`; `record_settle_gumol_dynamics.py` regenerates
that record at a new output path.

The separate `SETTLE_TWOFS_PROTOCOL.md` specifies a 100-step, 2 fs comparison
over 0.2 ps, with 11 sampled frames and investigation limits established before
the Gumol comparison. The maximum component differences were 3.32e-11 Å for
positions and 1.33e-12 Å/fs for velocities, below the respective 1e-5 Å and
1e-6 Å/fs limits. The sparse GROMACS reference, provenance, and Gumol result
are in `settle-lj-2fs-reference.json` and `settle-gumol-2fs-dynamics.json`;
`extract_settle_2fs_reference.py` and `record_settle_2fs_gumol.py` reproduce
the extraction and comparison records. This small fixed-cell trajectory does
not compare pressure or validate a realistic membrane, electrostatics,
thermostat, barostat, or long-term stability.

As a separate, unprespecified observation, the raw final-frame velocities
satisfied the continuous diagnostic's radial constraint check and its maximum
pressure-tensor difference was approximately 6.24e-6 bar. This is only one
0.1 fs step; it does not establish finite-step convergence. Unlike the earlier
LINCS trajectory comparison, this probe used GROMACS SETTLE. Neither test
establishes the time convention for Gumol's barostat, and the new case lacks
electrostatics, a thermostat, cell scaling and a realistic water environment.
The pressure correction is still not integrated or validated for production.

As a further exploratory check, `explore_settle_lj_timesteps.py` compared
unprojected GROMACS SETTLE states and pressures throughout the same 0.2 ps
duration at 0.1, 1 and 2 fs. All 2,001, 201 and 101 saved frames respectively
met the continuous solver's radial-velocity input check. The largest
pressure-component differences were 9.20e-6, 9.22e-5 and 1.85e-4 bar; the
independent analytic LJ force agreed with the exported force within 1e-12
kJ/mol/nm in these runs. The observed difference grows approximately with
timestep in this small example. These are **post hoc observations without a
production pass threshold**; they do not determine the barostat time level or
establish accuracy for many-water systems. The topology omits electrostatics,
temperature control and cell scaling. The summary and executable/input hashes
are in `settle-lj-timesteps.json`.

Reproduce using a new temporary output directory:

```bash
python validate_settle_lj_reference.py \
  --gmx /home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin/gmx_d \
  --output-dir /tmp/NEW-SETTLE-LJ-CHECK
python explore_settle_lj_timesteps.py \
  --gmx /home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin/gmx_d \
  --output-dir /tmp/NEW-SETTLE-TIMESTEPS --duration-ps 0.2
```
