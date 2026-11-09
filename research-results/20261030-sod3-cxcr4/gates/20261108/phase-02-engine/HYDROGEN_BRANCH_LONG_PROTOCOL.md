# Heavy-center hydrogen-branch trajectory comparison

The previous extreme light-center branch failed in both OpenMM platforms; do
not replace or revise that result. Test a distinct, more representative
hydrogen-constraint topology with one 12 Da center connected to three 1 Da
terminals. The three initially tetrahedral directions have length 0.109 nm;
use binary32-rounded target lengths on both sides. Use the existing balanced
constant force and initial velocity vectors, and start across a periodic
boundary in each of the two existing orthorhombic cells.

For both 1 and 2 fs, compare 2,000 steps of the existing experimental
full-step sequence with the dense mass-metric KKT and OpenMM Reference
projectors. Run fixed cells and semi-isotropic scaling with compressibility
4.5e-5 bar^-1, the existing target pressures and coupling time; the first
scale is the identity, and subsequent feedback uses the preceding pressure.
Both branches use the same proposed pressure ledger, so agreement cannot
validate that physical convention. There is no thermostat, force field or
Gumol integrator in this experiment.

At every step compare position, velocity, box, stage impulses and total
pressure. Apply the previously used long-water limits: 1e-6 nm position and
box, 1e-4 nm/ps velocity and 0.005 bar pressure. Set a separate impulse limit
of 1e-5 Da nm/ps for this longer comparison.
Require each branch's bond residual <1e-9 nm, radial residual <1e-9 nm²/ps,
and internal momentum residual <1e-9 Da nm/ps. Record maxima, first failing
step for each criterion, every hundredth checkpoint plus first and last, and
any exception. For scaled cases require a nonzero cell change >1e-8 nm and
an omitted postscale projection to produce a bond residual >1e-10 nm at
some step; fixed cells must change by <1e-12 nm. The omitted-projection
measurement is a control evaluated on the dense branch's affine trial, not a
second propagated trajectory.

All eight 2,000-step cases and controls must pass to pass this diagnostic.
Preserve all results, source and environment hashes. Success would only
support this small, synthetic shared-convention comparison and would not
establish physical constrained pressure, a production ensemble, thermostat,
membrane, force-field import, backend or timestep suitability.
