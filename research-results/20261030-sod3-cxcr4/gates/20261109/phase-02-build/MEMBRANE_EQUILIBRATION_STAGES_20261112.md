# Staged membrane equilibration: implementation readiness

This is a work specification, not a claim that either membrane is equilibrated.
The [pressure controls and structural measurements](MOVING_PROFILE_AND_STRUCTURE_20261112.md)
cover only eight femtoseconds per system. The proposed physical benchmark
remains gated by the water ensemble, an independently validated execution
path, suitable sampling and an approved measured compute/storage allocation.

## Stage 1: make a continuation reproducible

The current experimental molecular barostat stores its random generator and
proposal counter in memory and has no restart API. A saved coordinate frame
does not restore those states or the velocity-Verlet state. Before a long
run is divided across jobs, add a versioned end-of-step checkpoint containing
positions, velocities, cell, simulation step, system/topology and numerical
settings fingerprints, CSVR random state, barostat random state and its
proposal counter. Explicitly restore or reconstruct the integrator force
state without repeating a setup kick or constraint projection. Validate the
settings and fingerprint before restoring; reject incompatible or incomplete
checkpoints rather than silently reseeding.

The required regression is a split-versus-uninterrupted run with the same
seed and system, checking positions, velocities, cell, trial schedule,
proposals, decisions and constraint history after both accepted and rejected
volume moves. Exercise a split between proposal steps as well as immediately
after a proposal. A successful restart test is an engineering prerequisite,
not ensemble acceptance. It should be implemented in the simulation crate
after the running water investigation releases its source lock.

## Stage 2: bounded equilibration pilot

Use the existing constraint-consistent published POPC frame and prepared WALP
state as separately identified starting configurations. For an initial
engineering pilot, use explicitly seeded 1 fs CSVR/semi-isotropic pressure
settings at 303.15 K and 1 bar matching the already exercised controls, and
record each system's topology, force field, pressure and surface-tension
conventions. Retain all attempts. Record every-step constraint status,
temperature, volume and pressure proposal decisions; save structures at a
declared cadence and run the structural-series analyzer on them.

Choose the pilot length and cadence *before* launching from the measured
POPC and WALP pressure-coupled rates, available storage, and a stated compute
limit. A short pilot can detect instability, implementation errors and cost;
its apparent stability cannot establish slow membrane equilibration. Stop
and retain the failure if constraints, finite-state checks or restart checks
fail. Do not use the pilot to silently change the eventual acceptance rules.

## Stage 3: equilibration decision and physical benchmark

Before collecting data for an equilibration decision, prespecify independent
seeds, simulation length, sampling interval, nonoverlapping analysis windows,
minimum effective sample size and quantitative stationarity limits for
temperature, volume, lipid area, thickness and order. Justify a separate
WALP-specific structural reference and account for the peptide footprint.
If the samples are insufficient, correlated, drifting or reference criteria
cannot be justified, the decision is unresolved; it is not an automatic pass.

The resulting measurements and actual restart/output overhead must support a
concrete compute and storage proposal before the separately defined five
50 ns POPC production replicas are launched. Equilibration, failed attempts
and WALP runs are additional to those 250 ns. Passing POPC area alone does not
validate the other structures or systems.
