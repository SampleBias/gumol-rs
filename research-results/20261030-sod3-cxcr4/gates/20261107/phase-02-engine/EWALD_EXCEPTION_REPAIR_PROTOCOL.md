# Ewald exception repair: prospective validation

The original out-of-cutoff failure remains an unchanged historical record.
For the repair, treat each excluded or scaled pair as an explicit exception:
the reciprocal sum still includes the pair, so its short-range correction must
be evaluated regardless of the ordinary real-space cutoff. Apply the same
correction in direct and neighbor-list calculations, in force and energy,
atomic and molecular virials, molecule-move energy differences, and the host
correction to the GPU kernel. Ordinary unscaled pairs remain cutoff-limited.

Validate beyond-cutoff excluded and fractional-scaled pairs in both the
neighbor-list skin and beyond it; include bond-derived exceptions and explicit
pair scales, repeated topology entries, cross-molecule pairs, and changing
coordinates. Compare energies and Cartesian forces with independent analytic
pair-difference formulas and numerical energy gradients; compare atomic virial
with the force-position tensor and an independently evaluated finite strain.
Compare direct and neighbor-list results and evaluate both direct Ewald and
PME when available. Test a held-out geometry as well as the original failure.
Require finite outputs, no skipped checks, and numerical agreement stated in
the tests before running them. Repeat the existing in-cutoff GROMACS fixtures;
keep their historical results. A GROMACS rejection of the original geometry is
not a passing cross-engine reference. GPU execution is a separate device gate;
compile or host-only tests must not be described as a device pass.

For the explicit analytic checks, use internal Å units, cutoff `10`, damping
`0.3 Å⁻¹`, charge product `-0.24 e²`, 40 Å cubic box, and pair vectors
`(12, 2, -1)` and `(15, 1, 1)` Å. Evaluate scales `0` and `0.4`. Independently
computed with Python's `math.erf` and Coulomb conversion
`1 / 7.197589831304046` in Gumol's internal units, expected real-space
energies are respectively `(0.002731686878882335, 0.0016390118833195645)`
and `(0.0022131518812747177, 0.0013278911286200602)`. Expected forces on the
first atom for the four combinations are respectively
`(0.00022000026416839623, 0.0000366667106947327, -0.00001833335534736635)`,
`(0.0001319995933848174, 0.0000219999322308029, -0.00001099996611540145)`,
`(0.00014624351538372374, 0.00000974956769224825, 0.00000974956769224825)`,
and `(0.00008774610882064069, 0.000005849740588042712, 0.000005849740588042712)`.
Absolute bounds are `1e-12` for the real-space energy, force components and
direct-versus-neighbor comparisons; `1e-8` for finite-difference gradients and
`1e-10` for the pair-difference virial tensor. These engineering bounds do not
imply full electrostatics or ensemble validation.

For the device comparison, use a 40 Å cube, cutoff 10 Å and a four-atom chain
with charges `(0.5, -0.2, 0.4, -0.7)` and coordinates `(1, 1, 1)`,
`(2.4, 1.3, 1.1)`, `(13.5, 2.6, 1.4)` and `(16.4, 2.2, 2.5)` Å. Use
`Scale14(0.5)` and the default Ewald damping. Run direct Ewald and PME (1 Å
mesh spacing, order 4) separately with an actual CUDA device. Compare energy,
each force component and every atomic virial entry with the CPU solver at
`1e-8 + 1e-8 * abs(CPU)` internal units. Require device execution and fail on
fallback, missing device or GPU errors. This tests one synthetic device case,
not the study system or production throughput.

These checks address this exception boundary only. They do not validate the
full PME mesh, pressure coupling, constraints, membranes or study models.
