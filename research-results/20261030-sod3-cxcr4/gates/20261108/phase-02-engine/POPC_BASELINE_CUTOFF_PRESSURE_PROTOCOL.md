# Baseline-aware cutoff correction for related POPC pressure references

The small-strain follow-up failed several predeclared comparisons or
convergence checks. The separately specified
[baseline-aware synthetic correction](ewald-lj-baseline-correction.json)
passed inside- and outside-cutoff cases under stricter limits. Preserve both
earlier failures and the original seed-13061 passing result.

Repeat molecular-pressure comparisons for the three related cropped POPC
states (seeds 13061, 13079 and 13093) using ±1e-5 and ±5e-6 centroid
strains. Retain the prior Gumol CPU PME settings, OpenMM Reference direct
Ewald at 1e-10, exact saved state, topology, constraints, masses, pressure
limits, strain-convergence limits, and resources. Independently enumerate
every ordinary non-exception active pair whose cutoff membership changes
between the unstrained state and either endpoint. Verify topology molecule
groups, no switching or parameter offsets, finite parameters, cutoff and
periodic images. Apply the baseline-aware correction from the synthetic
protocol using OpenMM particle charges, Lorentz–Berthelot LJ parameters and
the Ewald real-space pair energy; record each crossing pair, membership,
distances and energy corrections. Ewald alpha uses OpenMM's documented
`sqrt(-log(2*tolerance))/cutoff` rule. Do not alter Gumol's forces or energy.

Compute corrected OpenMM pressure and require the two strain sizes to agree
within `0.05 + 5e-5*|P_ref|` bar per axis; compare Gumol with the finer
reference within `0.1 + 1e-4*|P_ref|` bar per axis. Require each case to
exercise at least one active crossing and the correction to change at least
one raw pressure by 0.01 bar. Recompare seed 13061's corrected pressure to
the earlier zero-crossing reference within the original pressure limit.
Record raw and corrected energies, pressures, counts, controls, versions,
hashes and failures. Bound each CPU worker to one thread, 2 GiB and 120 s.

Passing supports this static correction and reference on related states only.
It does not erase prior failures or establish general PME/force-field
conversion, pressure-ensemble sampling, membrane equilibration, GPU, WALP23
or a production configuration.
