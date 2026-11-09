# Exhaustive check of POPC cutoff-correction enumeration

The baseline-aware POPC pressure follow-up passed its predeclared checks, but
some cutoff corrections are large. Before relying on its optimized
near-cutoff candidate filter, independently compare the filter's pair sets
with an exhaustive all-pairs calculation on a regenerated seed-13061 state.
Preserve the completed reference result and verify its input/source hashes.

For each of the three axes and both ±1e-5 and ±5e-6 molecular-centroid strain
sizes, calculate baseline, plus and minus periodic distances for every atom
pair, without the optimized near-cutoff prefilter. Exclude the same explicit
Amber exceptions and pairs with both Coulomb and LJ interactions zero.
Compare the complete set of pairs whose endpoint membership differs from
baseline with the optimized correction enumerator on the same regenerated
state; require exact set equality. Independently calculate each pair's
baseline-aware direct-Ewald/LJ energy adjustment with scalar arithmetic and
require agreement within 1e-12 kJ/mol per pair and 1e-10 kJ/mol in each
summed adjustment. Require actual crossings in every axis/strain case,
synthetic positive and negative controls, finite values and bounded
resources. Record source/input/binary hashes, counts and failures; use one CPU
thread, a 2 GiB address-space limit and 120 s per calculation.

This is an audit of pair enumeration and correction arithmetic for one
related cropped state. It does not independently validate Amber conversion,
Ewald convergence, membrane sampling, GPU or a production ensemble.
