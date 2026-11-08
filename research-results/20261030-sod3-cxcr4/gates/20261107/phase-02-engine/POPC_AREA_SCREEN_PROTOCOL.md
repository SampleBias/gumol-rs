# Offline numeric POPC area screen

The approved [Phase 1 planning criteria](../../../../../docs/study-readiness/phase-01-criteria-proposal-v0.3.md)
specify a pure symmetric POPC bilayer at 303.15 K, five independent replicas,
and at least 50 ns of analyzed production per replica after separately
documented equilibration. The numeric screen uses projected area per lipid
`2 * |a × b| / N` in Å², one mean per replica, and a two-sided 95% Student-t
interval across the five means. Its provisional band is 60–73 Å²/lipid and
its maximum interval half-width is 2 Å²/lipid. Passing this numeric calculation
alone does not validate the membrane, sampling, topology or simulation.

Build a standalone, read-only numeric screen for already extracted in-plane
cell vectors. The input format declares a symmetric count in each leaflet,
temperature, five distinct replica IDs and positive distinct seeds, each
replica's equilibration-end time and an evenly spaced sequence of frame times
and in-plane vectors in Å. Require each sequence to span at least 50,000 ps
after its declared equilibration time. Equal cadence is a restriction of this
simple frame-average implementation, not an additional scientific claim.
Reject malformed, non-finite, degenerate, missing, unevenly spaced or
duplicate inputs. Compute the sample standard deviation of the five replica
means with four degrees of freedom and use `t(0.975,4)=2.7764451051977987`.

Always report this as a **numeric screen only**. The manifest is caller-supplied
and the tool does not verify trajectory provenance, simulation settings,
replica independence, equilibration, statistical independence, hydration,
leaflet membership, membrane thickness or WALP23. These remain explicit
study-readiness gates. Test the arithmetic and failures using synthetic data;
do not treat synthetic examples as a membrane result or launch the unapproved
250 ns benchmark.
