# Proposed post-scaling impulse convention, version 1

**Status: a fully specified research hypothesis, not an implemented or
validated pressure-coupling algorithm.** It deliberately defines a discrete,
one-step-lagged feedback law. It must not be substituted for the current
capture profile or interpreted as an established NPT ensemble. The numerical
identities below are necessary checks, not evidence that the pressure estimator
is physically correct. Reviewer selection and independent validation of the
completed application remain deferred.

## State and periodic geometry

The state at saved step `n` contains an orthorhombic cell `H_n`, unwrapped
positions `q_n`, peculiar velocities `v_n`, masses `M`, fixed holonomic bond
lengths, physical forces at `q_n`, and—after the first step—the preceding
step's pressure tensor and complete impulse ledger. Every bonded component is
made whole using its topology and a unique, bounded periodic image. An
ambiguous image, non-finite state, nonpositive mass or singular cell is an
error. Velocities are peculiar velocities: there is no affine streaming term
between the instantaneous cell jumps defined here.

For constraints `g(q,H)=0`, `J` is the Jacobian with respect to the unwrapped
particle coordinates in the current cell. A position projection `Π_H(x)` is
the locally unique minimizer of `½ Σ_i m_i |q_i−x_i|²` subject to the fixed
bond lengths. A velocity projection is the mass-metric projection of a trial
velocity onto `J(q,H) v=0`. Projection tolerances and image rules must be
explicitly versioned. Nonconvergence or nonuniqueness fails the entire step;
no completed record or partial state may be published.

## One step, with thermostat disabled

Let `h` be the step duration. The initial saved positions and velocities must
already satisfy constraints. An initial velocity projection used to construct
that state is an initialization operation, excluded from the first step's
pressure ledger. The first step uses the identity cell scale, so no invented
initial pressure is needed. Thereafter the scale for step `n→n+1` uses only
the completed `P_n`; it never reads the incomplete `n→n+1` ledger.

1. Apply a physical half kick at `(q_n,H_n)` and project its trial velocity.
   Record the velocity-projection impulse `J^A_i = m_i(v_i^A−v_i^trial)` at
   the whole-molecule positions `q_n`.
2. Drift `q^d=q_n+h v^A`. Project `q^p=Π_Hn(q^d)`, set
   `J^D_i=m_i(q_i^p−q_i^d)/h`, and update the half-step velocity by
   `(q^p−q^d)/h`. Record `J^D` with lever arms at `q^p`.
3. For subsequent steps compute diagonal scale entries
   `s_x=s_y=1−κh( P_target,lat−(P_n,xx+P_n,yy)/2 )/(3τ)` and
   `s_z=1−κh(P_target,z−P_n,zz)/(3τ)`, after conversion to consistent units.
   Set `H^+=S H_n` and `q^a=S q^p` using the same unwrapped images and fixed
   origin. The first step uses `S=I`. Velocities are not affinely rescaled.
   Project `q^+=Π_H+(q^a)`, set `J^S_i=m_i(q_i^+−q_i^a)/h`, and add the
   corresponding displacement divided by `h` to the half-step velocity.
   Record `J^S` with lever arms at `q^+`.
4. Rebuild cell-dependent force state and evaluate physical forces at
   `(q^+,H^+)`. Apply the second physical half kick and project the resulting
   velocity at `q^+`, recording its impulse `J^B`. The saved `q_{n+1}` and
   `v_{n+1}` are these final projected positions and velocities. Check both
   bond lengths and `J(q^+,H^+)v_{n+1}=0` before saving.

The scalar compressibility and pressure targets above are explicit inputs to a
future research-only profile; no existing values or defaults are authorized
by this document. A nonpositive scale, cutoff violation, invalid force, image
ambiguity, projection failure or failed write invalidates the attempt. There
is no thermostat or restart claim in version 1.

## Pressure and impulse ledger

For each of `A`, `D`, `S`, and `B`, keep the actual per-particle impulse and
its specified stage geometry; do not reuse a projection's position correction
as a second velocity impulse. At a stage `j`, choose a common whole-molecule
reference `R_m^j` for each independent constrained molecule and define

`W_j = Σ_i sym[(q_i^j − R_m^j) ⊗ J_i^j] / h`,

where `sym(X)=(X+Xᵀ)/2`. Internal constraint impulses must sum to zero within
each molecule within a recorded tolerance. The references and lattice images
used for the lever arms must be the same ones used by the projection. `W_j`
has energy units. This is a **step-average impulse moment**; it is not an
instantaneous force estimate at a single point in time.

After step completion define the proposed feedback tensor

`P_(n+1) = [K(v_(n+1)) + W_phys(q_(n+1), H_(n+1)) + W_A+W_D+W_S+W_B] / V_(n+1)`,

with `K=Σ_i m_i v_i⊗v_i` and an image-aware physical virial using the engine's
documented sign convention. This deliberately combines endpoint kinetic and
physical virials with interval-averaged constraint moments. Its time label and
one-step feedback lag are part of the definition, not a claim of equivalence to
GROMACS saved pressure or the existing provisional `2*position_virial` rule.
The numerical identity `Σ_j J^j = M(v_after constraints − v_before constraints)`
must be checked after subtracting physical kicks; thermostat impulses do not
exist in version 1. Pressure must be recalculated from the ledger, not from
the magnitudes of coordinate corrections alone.

## Before implementation or scientific use

An independent, double-precision implementation must first compare the full
ordered states and each impulse at matched stages: identity and nonidentity
scales; moving dimers and rigid water; coupled constraints; periodic crossings;
nonzero forces and velocities; multiple cells and timesteps. Check linear and
angular impulse conservation, image/translation and axis-permutation
invariance, zero-coupling behavior, finite-strain work, constraint residuals,
energy/work accounting and convergence with timestep. Separately align saved
state and pressure timing with reference engines; a GROMACS frame saved at a
different projection stage is not a direct target. Prespecify acceptance limits
and held-out cases before evaluating any implementation.

The record must pin the exact executable, source/input snapshots, convention
version, all seeds if later introduced, time labels, cell and trajectory
segments, projection settings, per-stage ledger or verifiable digests, and
failure state. Protect executable availability outside Git; hashes by
themselves do not authenticate origin. Independent reference and ensemble
validation, POPC/WALP23 benchmarks and study models remain separate gates.

For background on constraints and pressure coupling, see the official
[GROMACS molecular-dynamics reference](https://manual.gromacs.org/current/reference-manual/algorithms/molecular-dynamics.html)
and [OpenMM barostat documentation](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html).
