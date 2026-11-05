# Dispersion and pressure diagnostic

Status: **the pressure-coupled membrane gate remains open**. This follow-up
compares long-range correction conventions and adds an explicit Gumol input
option. It does not establish that a constrained NPT trajectory is valid.

## Why this matters

The original [Lipid21 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9007451/)
used a 10 Å real-space cutoff, an analytical dispersion correction to energy
and pressure, semi-isotropic Berendsen pressure coupling, and a Langevin
thermostat. Its POPC runs comprised three 300 ns simulations, with reported
area per lipid 63.92 ± 0.09 Å² and head-to-head thickness 38.50 ± 0.20 Å.
Those numbers are simulation reference values under its protocol, not automatic
acceptance bounds for a different system or pressure algorithm.

Previous static comparisons deliberately disabled the dispersion correction
in all engines. The `amber_dispersion_correction = true` setting now enables
Gumol's existing tail formulas for Amber Lennard-Jones type pairs during
import. It is **off by default**, requires a periodic box, and does not change
the public `AmberOptions` Rust struct or existing inputs. The enabled model
assumes a homogeneous distribution beyond the cutoff and uses all ordered
type counts, including self and excluded pairs. These assumptions are
especially important for an inhomogeneous lipid/water membrane; the
[GROMACS documentation](https://manual.gromacs.org/2020/reference-manual/functions/long-range-vdw.html)
describes the limits of such corrections and a different excluded-pair
convention. This opt-in is an approximation for investigation, not a completed
membrane validation.

## On/off comparisons

At the common 307.2635 nm³ fixed box and 10 Å cutoff, the results were:

| Diagnostic | Correction to energy, kJ/mol | Pressure-related quantity, bar |
| --- | ---: | ---: |
| Native GROMACS 2024.5, `DispCorr = EnerPres` versus `no` | -3162.0074 | -341.7676 change in reported pressure |
| Gumol, new Amber option on versus off | -3161.3900 | -341.5751 change in reported pressure |
| OpenMM 8.6.1, dispersion on versus off | -3161.5108 | -170.8741 from minus the finite-difference energy–volume derivative |

GROMACS evaluated the original rounded input coordinates and input velocities
at step zero; Gumol used the whole 2 ps configuration from replica 1 and
performed a one-step constrained NVT on/off diagnostic with matched seeds.
They share the same box and cutoff but the GROMACS and Amber topologies have
the previously documented parameter-rounding and pair-counting differences.
The quoted energy and pressure values are **on minus off**, not absolute
pressure agreement between the programs. `engine-comparison.json` includes
the raw absolute Gumol pressures for transparency; they are not validated.

OpenMM's last-column value is an energy derivative, not a measured OpenMM
virial pressure. We evaluated the same OpenMM `NonbondedForce` with its
dispersion correction on and off at three box volumes, then applied a centered
finite difference. The force model for this isolated on/off calculation was
`CutoffPeriodic`; unrelated forces cancel. The existing Gumol tail pressure
uses a virial correction and is not the negative volume derivative of its
reported tail energy. The GROMACS virial result and OpenMM energy derivative
therefore must not be treated as the same quantity. `formulas.json` records
the values, volume points and checksums. A separate Gumol example enabled its
existing tail terms after import and reproduced the analytical energy and
pressure differences to approximately 1e-10 kJ/mol and 1e-4 bar respectively.

These comparisons explain a material change when the correction is enabled;
they do not establish either a correct pressure ensemble or equivalence of
full force fields. No prospective thresholds were assigned to this exploratory
comparison.

## Constraint virial: a reproduced pressure discrepancy

An isolated two-particle rigid dimer with zero center-of-mass velocity and no
external forces gives a reproducible discrepancy. After one 0.01 fs step,
Gumol's constrained Velocity Verlet reported **+0.18923519 bar**. The
analytical centripetal constraint contribution is **-0.18923519 bar**, giving
a corrected scalar pressure close to zero. Double-precision GROMACS `md-vv`
and LINCS gave **+2.88e-8 bar** at that step; its starting coordinates and
velocities are rounded slightly in the supplied GRO. The bond and radial
relative velocity remained constrained. The analytical correction also brought
the three diagonal stress components within 1e-6 bar of the GROMACS result.
This controlled example demonstrates
a missing contribution to the reported scalar pressure for this case; it does
not measure the resulting error for the membrane. See
`constraint-dimer.json` and `examples/constraint_virial_audit.rs`.

Code inspection is consistent with this result: Gumol's constraints correct
positions and velocities, while the atomic virial used by `System::stress()`
is assembled from pair, bonded and long-range terms; the anisotropic barostat
uses that stress. Constraint contributions can matter for pressure, as also
illustrated by the [LAMMPS SHAKE documentation](https://docs.lammps.org/fix_shake.html).
The absolute pressures of the short Gumol membrane smoke are not a matched
comparison to GROMACS and do not quantify the membrane error. Implement and
validate the required constraint virial and its timing, including the stress
tensor and independently matched constrained systems, before using the
barostat for this study. The new dispersion option alone does not fix this.

## Reproduction

The `audit_dispersion_correction.py` script takes the corrected Amber topology
and a whole fixed-box Amber restart. It computes Gumol's present type-count
formulas and the OpenMM on/off energy at three volumes. It does not enable the
new input setting or run dynamics. Build `examples/amber_tail_audit.rs` with
`cargo build --release --features pme --example amber_tail_audit` to check the
existing Gumol implementation directly.

For the native GROMACS check, copy the preceding `gromacs-rerun.mdp`, change
only `DispCorr = no` to `DispCorr = EnerPres`, and run `gmx_d grompp` on the
original topology and GRO. Run `gmx_d mdrun` with zero steps, once for the
original no-correction TPR and once for the modified TPR. Extract `Potential`,
`Pressure`, `Disper.-corr.` and `Pres.-DC` with `gmx_d energy`. Do not use
`mdrun -rerun` to infer pressure: GROMACS explicitly omits virial and pressure
for rerun trajectories.

For the Gumol check, use the restored Amber topology, the whole 2 ps restart,
the same seeded NVT input twice, `amber_dispersion_correction = true` and
`false`, and output energy and pressure at one step. The saved values do not
represent equilibrated membrane properties.

Reproduce the dimer check with `cargo run --release --example
constraint_virial_audit`. For GROMACS, run `gmx_d grompp -f dimer.mdp -c
dimer.gro -p dimer.top -o dimer.tpr`, `gmx_d mdrun -s dimer.tpr -nt 1 -nb cpu
-deffnm dimer`, then select `Pressure` using `gmx_d energy -f dimer.edr -dp`.
