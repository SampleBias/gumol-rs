# Minimized TIP3P trajectory follow-up

The [1 fs](tip3p-independent-reference-1fs.json) and [2 fs](tip3p-independent-reference-2fs.json)
reference replays failed their prospective comparisons. The original unrelaxed
water box produced initial post-half-kick temperatures of roughly 421 K and
783 K, respectively, and large pressures. Preserve those failures. Build a
separate minimized fixture from the same XML/PDB using OpenMM Reference,
direct Ewald at 1e-10, 0.7 nm cutoff, no dispersion correction, all 342 rigid
water constraints, force tolerance 10 kJ/mol/nm and at most 1,000 minimizer
iterations. Apply constraints before minimization; require finite decreasing
energy, the 1e-4 constraint bound, and successful Amber/PDB particle,
exclusion, coordinate and cell audits. Record forces and do not assume
minimizer convergence merely because an iteration cap was reached.

Repeat the original two 500-step trajectory and reference protocols using
this separately pinned fixture. Require the measured Gumol initial saved
temperature to be within 5 K of 303.15 K after its half-kick. In addition to
the original 500 pre-step states, save and compare the final coordinates,
velocities, cell, temperature and constraints after the 500th step, using
the original trajectory bounds. All force, pressure, thermostat, strain,
resource and error limits are otherwise unchanged. This failure-motivated
follow-up is not an untouched independent confirmation, an equilibrated water
ensemble, a membrane reference or a production setting.
