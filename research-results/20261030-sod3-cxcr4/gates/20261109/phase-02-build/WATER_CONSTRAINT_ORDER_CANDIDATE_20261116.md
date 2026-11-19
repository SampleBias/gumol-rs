# Constraint ordering candidate: prospective experiment

The first-five-step diagnostic found same-binary numerical differences by the
first completed step, before any pressure proposal, after identical initial
static force evaluations. `ConstraintModel::add_molecule` collects hydrogen
bonds from a `HashSet` without an explicit order; water hydrogen labels and
the order of general constraint projections can therefore vary between
processes. This is a plausible contributor, not an established cause.

In an isolated copy of the current source, sort the collected bonds by their
atom-index pair before constructing water or other hydrogen-bond constraints.
Do not change the main source or the frozen historical results. Build a
separate CPU/PME release binary and record the source patch, revision, build
command and executable hash. Run the same 500-step fixture at 1 fs and 2 fs,
twice per timestep, with the original replica-1 seeds, matched-COM projection,
20 pressure trials, one CPU thread, 120-second process limit and 4 GiB
address-space cap. Apply the same completeness, constraint and within-pair
comparison limits as the [current-build control](CURRENT_BUILD_WATER_CONTROL_20261116.md).
Retain every run and failure in a new output directory.

Also compare each candidate's saved states with a current-build control as
descriptive data; do not require equality across builds and do not use this to
change the frozen same-binary limits. A reproducible candidate supports the
ordering hypothesis only within this fixture; it neither proves the physical
correctness of constraints nor qualifies long-time pressure or ensembles.
Before any promotion, separately run meaningful constraint/integrator tests,
independent force and pressure checks and the affected Phase 2 gates for water
and membranes. Preserve all previous variability and failure records.
