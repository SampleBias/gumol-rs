# Local POPC reference and performance investigation

The 32,512-atom prepared POPC system, its native saved-state forces and all
25,856 native constraint targets are locally available. OpenMM 8.6.1 and
double-precision GROMACS 2024.5 are available, but neither exposes a GPU in
this environment. This check uses the existing normalized Amber topology and
the previously compared saved POPC state; OpenMM evaluates the same topology,
so this comparison cannot rule out a shared conversion error.

The source [Lipid21 bilayer dataset](https://zenodo.org/records/14776136)
includes POPC topology, coordinates, run parameters and a 475.9 MB
trajectory. Its description says the trajectory comes from a 500 ns
simulation with the initial 100 ns removed. The existing local source topology
and coordinates match the published MD5 checksums. The downloaded POPC run
input and complete trajectory also match their published MD5 checksums.
GROMACS reports a 2 fs stochastic
integrator, 300 K reference temperature, semi-isotropic pressure coupling,
1 nm cutoffs and dispersion correction. This is a useful external source of
POPC reference configurations; its applicability to the intended Gumol
ensemble remains to be verified.
The dataset does not provide WALP23/POPC.

GROMACS read 4,001 frames from 100 to 500 ns, spaced 100 ps apart. Coordinates
have 0.001 nm precision and the trajectory contains no velocities or forces;
direct force comparisons therefore need an explicit geometry and constraint
audit. From the 128-lipid system's orthorhombic box, the exploratory mean
projected area per lipid is 0.63099 nm². The eight non-overlapping 50 ns block
means range from 0.62566 to 0.63719 nm²; the first and second 200 ns means
are 0.63328 and 0.62873 nm². These are descriptive results from this one
published trajectory, not proof of stationarity or a Gumol membrane result.
The analysis manifest SHA-256 is
272a3cffb8f023e39c175c144e919435a81e923533377eb0590efbb73b8d9a8e.
The original trajectory is retained under the ignored generated directory.

An exploratory audit extracted frames at 100, 300 and 500 ns. All 32,512
atom names and residue names in each frame match the published source order.
Compared with the 25,856 native distance targets, 25,193–25,243 distances per
frame exceed the 1e-4 relative geometry limit; maximum relative differences
are 0.0139–0.0153. The compressed 0.001 nm coordinates and potential
differences in constraint conventions must be investigated before these
frames can be treated as valid native constrained configurations. The
geometry-audit manifest SHA-256 is
59b92c8b7db9655380d9f952c65fbc7ed257cfa870d1c3ba599f967ebb8dd396.

## Benchmark

The initial OpenMM CPU benchmark used one CPU thread, fixed-cell Verlet NVE
at 1 fs, the same saved coordinates and velocities, the same 25,856 target
distances, 1 nm nonbonded cutoffs and dispersion correction. OpenMM PME used
alpha 4.5/nm and a fixed 336×336×420 mesh, previously checked for convergence
on this state. This is not the same integration/thermostat, PME grid, hardware
or output workload as the 1,000-step Gumol L4 NVT pilot.

- **OpenMM Reference:** all initial force components passed the existing
  absolute-plus-relative comparison; the largest absolute difference was
  0.00319 kJ/mol/nm. Ten steps completed at 5.535 seconds per integration
  step on average. Constraint geometry was sampled at steps 5 and 10; the
  maximum sampled relative error was 2.93e-8. The run does not establish
  every-step geometry, energy conservation, equilibration or long-run speed.
- **OpenMM CPU:** the first attempt stopped before dynamics because 21 force
  components exceeded the unchanged comparison limits; the maximum absolute
  difference was 0.03870 kJ/mol/nm. A separately specified 100-step speed
  investigation retained that failed screen and averaged 0.919 seconds per
  integration step. Its maximum constraint error sampled every ten steps was
  2.93e-8. This timing is provisional: the force path has not passed the
  required accuracy screen, and the cause of the discrepancy is unconfirmed.

The Reference attempt's sampled records are at steps 5 and 10. Its old log
and free-text sample-scope line incorrectly say ten-step intervals; the
machine-readable sample steps and protocol confirm the actual five-step
interval, and the runner wording has been fixed for future attempts.

The retained generated manifests, in chronological order, have SHA-256:

- Initial CPU force-screen failure:
  86aa8fc4106a8bb0ff96f48e9368fe472fb3a08769c08ff2eb957c0a26dcee78.
- Reference benchmark:
  06251a067f0259e871f3ea78be972407bfe649adf17bdc49197b204a2f48382d.
- CPU speed investigation with force failure retained:
  069dd6d83ff19e9572a81299eb0e7be4bcc64a36b6a776ed1de272c17f56b970.

The runs and reference files are stored under ignored generated directories,
not Git. Phase 2 remains open for independently qualified ensemble and
pressure behavior, structural equilibration, and physical benchmarks. The
next useful action is to audit representative published POPC frames, their
constraint geometry and atom mapping, then compare forces using a documented
precision and reference protocol; a separate WALP reference remains necessary.
