# Interacting TIP3P constrained-pressure and thermostat trajectory comparison

Build one periodic water-only engineering fixture independently from OpenMM's
Amber14 TIP3P XML using a 1.55 nm cubic solvent box. Preserve its PDB and
export a separate Amber topology/restart, retaining the XML masses, charges,
bond/angle terms and exclusions. Verify the number of complete O/H/H waters,
neutrality and atom mapping; no salt or membrane is included. This one box is
not a physically equilibrated reference or a production setup.

Run Gumol's experimental molecular-scaling pressure path with 0.7 nm cutoff,
order-6 PME, 0.04 nm target mesh spacing and requested 1e-9 accuracy. Use
hydrogen-bond and rigid-water constraints, explicit constrained degrees of
freedom, seeded projected-temperature initialization at 303.15 K, and the
reference-bounded Berendsen thermostat at 1 ps and diagnostic semi-isotropic
Berendsen pressure control at 2 ps, 1 bar, 4.5e-5 bar^-1. Separately run 500
steps at 1 fs and 500 at 2 fs. Check every saved constraint and retain every
state. Reject invalid or non-finite trajectories and invalid cells.

Independently create the reference directly from the XML/PDB, retaining
flexible bonded potentials while enforcing all three rigid-water distances.
Use OpenMM Reference direct Ewald at requested accuracy 1e-10 and the same
cutoff, no dispersion correction, matched masses, coordinate order and
exclusions. Start from each Gumol saved initial position/velocity state, then
independently apply the documented thermostat, constraint projection,
molecular centroid scaling and half-kicks at every step. Obtain each diagonal
pressure from plus/minus 1e-5 molecular-centroid energy strains and molecular
center-of-mass kinetic stress. Identify every active, ordinary pair crossing
the unshifted cutoff and use the previously tested baseline-aware correction
with the reference Ewald real-space pair potential. Verify the restored
context state after strain probes. Record cutoff crossings rather than
silently accepting a derivative across a discontinuity.

At every state require periodic positions within 1e-4 nm, velocities within
0.01 nm/ps, cell lengths within 1e-6 nm, temperature within 0.1 K, and
diagonal pressure within `0.25 + 1e-4*|reference|` bar. Compare every force
component within `0.01 + 1e-4*|reference|` kJ/mol/nm and every constrained
distance to a 1e-4 relative error. These prospective engineering screens are
not general physical-accuracy claims. Preserve any failure and the first
failed frame; do not reinterpret it as a pass. Require actual force, motion,
thermostat scaling and cell response.

Use one CPU thread with a 2 GiB virtual-address-space and 300-second wall
limit per trajectory or reference worker. Record versions, inputs, source,
executable, script hashes, resources and failures. If the reference does not
fit those limits, record that outcome and revise the experimental budget
separately. This is a short interacting water test of a deterministic
diagnostic coupling; it does not establish an NPT distribution, membrane
behavior, protein/metal parameters, production hardware or timestep.
