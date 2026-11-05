# Berendsen scaling: open validation issue

Status: **investigation required**. The constraint-virial and membrane gates remain open. This is an analysis of the formulas and documented input convention, not a trajectory comparison or a production validation. No scientific default has been changed.

Both barostat structs describe `tau` as a number of integration timesteps, and both TOML readers pass the `timestep` value from the barostat table through unchanged. For hydrostatic target and diagonal stress with identical entries, write `q = compressibility * (target_pressure - measured_pressure) / tau`. The current isotropic implementation sets its next length scale to `cbrt(1 - q)`, whereas the anisotropic and semi-isotropic implementations set the corresponding diagonal entries to `1 - dt * q`. For small `q`, the isotropic length factor is `1 - q/3 + O(q²)`. Thus, under the stated shared `tau` convention, the two implementations do not generally give the same first-order response to the same isotropic stress. The anisotropic expression also includes the numerical integration timestep even though `tau` is documented in units of that timestep.

The [GROMACS 2024.5 pressure-coupling description](https://manual.gromacs.org/2024.5/reference-manual/algorithms/molecular-dynamics.html#berendsen-pressure-coupling) uses a linear cell-scaling matrix with `Δt/(3 τp)` when pressure coupling is applied every step. This comparison suggests that coupling-time units and scaling factors need reconciliation; differences in the isotropic cube-root formula and engine time levels must be accounted for rather than assumed identical at finite steps. GROMACS notes that Berendsen coupling does not produce the exact NPT ensemble; the study plan uses it only for equilibration.

## Validation required before using these barostats for the study

1. Specify one unambiguous coupling-time convention and convert TOML and Rust API values explicitly. Preserve historical behavior until any change is deliberately exposed and documented.
2. Before observing new comparisons, define synchronized inputs, pressure/stress time level, physical units, and acceptance limits based on the reference precision and timestep. Compare isotropic, full anisotropic and semi-isotropic responses for an unconstrained system with isotropic stress at several timesteps and coupling strengths, using native double-precision GROMACS and analytic first-order scaling.
3. Check directional response under unequal lateral and normal stress, no shear in semi-isotropic mode, sign, volume change and behavior as the timestep decreases. Compare cell matrices and positions at matched steps, not merely the barostat's internal scale.
4. Separately complete the constraint-virial, thermostat, cell-scaling and membrane ensemble checks described in [the pressure progress record](../research-results/20261030-sod3-cxcr4/gates/20261105/dispersion/PRESSURE_PROGRESS.md). Passing a scaling check alone does not validate pressure under constraints.

Record the reference executable and input hashes, versions, outputs, limits and deviations. If the implementations differ under the matched convention, add an explicit corrected mode or versioned migration and independently test compatibility rather than silently changing existing simulations.

## Prespecified force-free diagnostic (2026-11-05)

Use one neutral argon atom at rest in a 4 nm cubic box with no forces, no constraints, no thermostat and no center-of-mass removal. Run four 1 fs and 2 fs steps separately. Set the reference pressure to 100 bar, compressibility to 0.01 bar⁻¹ and the physical coupling time to 1 ps. These deliberately exaggerated values amplify the scaling difference and are not a production protocol. GROMACS 2024.5 double precision uses Berendsen pressure coupling every step, `md-vv`, and isotropic or semi-isotropic coupling. Gumol uses a barostat `timestep` of 1000 or 500 integration steps respectively. Use the same isotropic target and compressibility on each axis.

For each case, compare the first observed non-identity box-length scale relative to the original box, rather than assuming that saved step labels have identical update timing. The predeclared investigation limit is an absolute 2e-5 in the dimensionless length scale on every axis. Save all step labels and box lengths; require zero reported pressure and verify the atom remains stationary so that a scaling comparison is meaningful. Compare Gumol's isotropic and semi-isotropic cases independently with their GROMACS counterparts and with the documented analytic first-order factor `1 - (dt / 3 tau_p) * compressibility * (target - pressure)`. This is a deliberately narrow diagnostic: it does not establish finite-step equivalence, constraints, normal force fields or membrane behavior. A failed trigger blocks claiming agreement; it does not by itself specify a production fix.

The initial preprocessing attempt stopped before dynamics because GROMACS issued
its standard warning that Berendsen coupling does not produce an exact ensemble.
For this deliberately synthetic equilibration diagnostic, permit exactly that
one warning and reject any other warning. This amendment was made before any
box-scaling result was obtained.

The first dynamics attempt then stopped because the extraction script assumed
GROMACS returned energy terms in selection order; GROMACS instead placed the
pressure column before the box columns. The saved output contained the first
isotropic box trajectory, but was not compared to Gumol. The script now
extracts pressure and box dimensions separately and checks their timestamps.
The predeclared scaling limit was not changed.

Here “stationary” means that the exported velocities remain zero; the
barostat rescales the atom's position with the box. This clarification and an
explicit nonzero exit when a comparison exceeds its limit were added before
archiving the final repeat; the numerical limits and input parameters were not
changed.

## Results and experimental mode

The [original recorded comparison](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/barostat-scaling-result.json) checked the first non-identity scale at 1 fs and 2 fs. Isotropic differences from GROMACS were 1.11e-7 and 4.45e-7, below the 2e-5 investigation limit. Legacy semi-isotropic differences were 6.67e-4 and 3.33e-3, above the limit. The script exits nonzero when any case exceeds the limit. The archived protocol and original script are saved alongside the result.

An opt-in `scaling = "reference-linear"` mode was then added for semi-isotropic coupling, with the barostat `timestep` interpreted as a positive number of MD steps. The historical scale remains the default. A [post hoc repeat](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/barostat-reference-linear-result.json) on the same force-free inputs matched the GROMACS first scale within 8.4e-14 at both timesteps. This is a development regression on cases used to identify the difference, not a prospective independent validation. GROMACS first reported the scaled box at time one MD step; Gumol first applied it at step two. The comparison intentionally paired first non-identity scales, so it does not resolve this update-timing difference. The option is experimental, and neither it nor the legacy mode is validated for the study's membrane equilibration. In particular, the constrained-pressure gate remains closed.

Run the post hoc check with a newly created output directory:

```bash
python3 research-results/20261030-sod3-cxcr4/compare_barostat_scaling.py \
  --gmx /path/to/gmx_d --gumol /path/to/gumol \
  --output-dir /tmp/NEW-BAROSTAT-COMPARISON --reference-linear-only
```

Further work must compare synchronized step-by-step pressure, forces, cell scaling and positions under unequal stresses and realistic dynamics, then address constraints and thermostat interactions. Do not interpret the initial scale alone as a membrane or NPT validation.

## Unequal-stress check

A separate [predeclared one-atom protocol](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/barostat-unequal-stress-protocol.md) used a nonzero x velocity to give different lateral and normal kinetic stresses. The [recorded result](../research-results/20261030-sod3-cxcr4/gates/20261105/final-push/barostat-unequal-stress-result.json) met its numerical investigation limits at 1 fs and 2 fs. The largest initial diagonal stress difference was about 1.60e-5 bar, and the largest first-scale difference was about 5.34e-11. This check also exercises GRO velocity import after the Chemfiles unit correction.

This is a different input from the first force-free check, but the experimental scaling formula had already been selected using the earlier result. The comparison again pairs the first non-identity scales: GROMACS reports its first scale after one step and Gumol after two. It does not establish synchronized dynamics, pressure timing, force-driven behavior, thermostat interactions or constrained membrane equilibration. The archived result includes the inputs, tool hashes and measured values; raw run files are temporary.
