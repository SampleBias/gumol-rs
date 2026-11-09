# Fixed-volume constrained TIP3P energy-conservation investigation

Use the separately minimized 114-water TIP3P fixture to run fixed-volume,
unthermostatted, constrained velocity Verlet for 5,000 steps at each of 1 fs
and 2 fs, with independent seeded velocities projected and rescaled to
303.15 K. Use order-6 PME, 0.02 nm target spacing, requested accuracy 1e-9,
0.7 nm cutoff, explicit 342 water constraints and the in-step geometry guard.
Save positions and potential/kinetic energies every 10 steps, and forces
every 500 steps. Use one CPU thread, a 2 GiB virtual address-space cap and
300 seconds per case. Keep the fixture, software, settings, outputs, hashes,
resources and failures.

The imported ordinary pair potential is unshifted at its cutoff. For each
saved state, independently subtract the real-space LJ and Ewald pair energy at
the cutoff for every ordinary pair currently inside it, using the actual
recorded Gumol Ewald splitting parameter and XML particle parameters. This
defines a continuous shifted-energy diagnostic with unchanged forces; it is
not a change to the simulated potential. Exclude all intrawater pairs. Report
both raw and shifted total-energy changes and their largest deviations from
the first state. Require maximum shifted deviation no greater than 0.05 kJ/mol
per water, finite values, complete times, unchanged cell and the in-step
constraint guard. This is a prospective engineering threshold, not a
universal accuracy or physical equilibration claim.

At the 11 saved force checkpoints, independently evaluate XML-based OpenMM
Reference direct Ewald at requested 1e-10 accuracy. Require every force
component within `0.01 + 1e-4 |reference|` kJ/mol/nm, and potential-energy
changes relative to the first checkpoint within
`0.01 + 1e-5 |reference change|` kJ/mol. Check atom order, exclusion and cell
identity. Apply a 2 GiB virtual-address-space and 180-second wall limit to
each reference comparison worker. Record all cutoff shifts and failures.

These 5 and 10 ps unthermostatted, initially minimized single-box diagnostics
do not establish pressure coupling, ensemble sampling, membrane observables,
production configuration or long-term energy conservation.
