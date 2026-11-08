# Static POPC perturbations for a prospective cutoff test

Before selecting a revised cutoff, generate three new static configurations
from the previously studied POPC Amber state. For each, use a NumPy PCG64
generator with seeds 13061, 13079 and 13093. Translate each Amber residue as
a rigid group, independently along each axis by a uniform value in
`[−0.01, 0.01]` Å; retain the original topology and cell. Write coordinates
to Amber restart precision (seven decimals), hash all files, and verify maximum
translation and within-residue geometry to that serialization precision.

These are unseen related perturbations, not independent membrane preparations,
equilibrated configurations, or a dynamics benchmark. Use no trajectory frame
and do not infer physical validity from them. Freeze generation parameters and
their hashes before testing any revised rule. Rule selection, references and
acceptance criteria will be specified in a separate protocol before execution.
