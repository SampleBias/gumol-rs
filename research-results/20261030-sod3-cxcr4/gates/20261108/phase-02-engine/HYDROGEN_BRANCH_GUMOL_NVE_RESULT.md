# Gumol hydrogen-branch NVE comparison

**All four targeted comparisons passed.** The [prospective protocol](HYDROGEN_BRANCH_GUMOL_NVE_PROTOCOL.md)
compared the repository's CPU velocity-Verlet integrator and hydrogen-bond
constraints with an independently integrated OpenMM Reference system. Each
case contained a tetrahedral three-hydrogen branch and one particle with an
explicit Lennard-Jones interaction, in a fixed orthorhombic cell. Two cells
and timesteps of 1 and 2 fs were tested for 2,000 steps each, with a
constraint component crossing a periodic boundary. The OpenMM system was
initialized from Gumol's post-setup state; subsequent integration was
independent. Frames were compared at every step.

| Quantity | Largest observed value, first run | Prespecified limit |
| --- | ---: | ---: |
| Position difference | 2.98e-10 nm | 1e-5 nm |
| Velocity difference | 1.87e-9 nm/ps | 1e-4 nm/ps |
| Force difference | 1.75e-7 kJ/mol/nm | 1e-4 kJ/mol/nm |
| Potential-energy difference | 2.11e-9 kJ/mol | 1e-5 kJ/mol |
| Bond-length error | 1.09e-11 nm | 1e-8 nm |
| Gumol total-energy drift | 5.24e-6 kJ/mol | 5e-4 kJ/mol |
| OpenMM total-energy drift | 5.24e-6 kJ/mol | 5e-4 kJ/mol |

The initial largest force component was 2.95 kJ/mol/nm in each case. The
[machine record](hydrogen-branch-gumol-nve.json) includes per-case maxima,
checkpoints, pinned source and executable hashes, and reference versions;
raw frames were held in memory and were not committed. The reference force
was also checked against an analytical Lennard-Jones calculation, and the
comparator was checked for non-finite and out-of-limit values.

After the first run, the Rust driver was formatted and all four cases were
repeated as specified in the [follow-up](HYDROGEN_BRANCH_GUMOL_NVE_FORMAT_FOLLOWUP.md).
The [repeat report](hydrogen-branch-gumol-nve-formatted.json) also passed all
cases. Its maxima were 2.85e-10 nm for position, 1.91e-9 nm/ps for velocity,
1.79e-7 kJ/mol/nm for force and 5.24e-6 kJ/mol for either energy drift.
The detailed numerical results were not bit-identical between runs; their
cause was not determined. The [first-run source snapshot](hydrogen-branch-gumol-nve-original-example.rs.txt)
matches the hash in the original report. The formatted driver differs by
whitespace and an optional trailing argument comma. The first binary was
replaced by the rebuild and is not retained.

The example was built offline with rustc 1.99.1 and cargo 1.99.1; the
reference used Python 3.12.15, NumPy 2.5.4 and OpenMM Reference
8.6.1.dev-b399af4. BLAS, OpenMP and Rayon were limited to one thread.
This is a small, synthetic fixed-cell NVE check. It does not validate pressure
or barostat timing, thermostat behavior, full force-field import, a GPU path,
membrane dynamics, real study systems or production ensemble suitability.
The earlier failed light-center pressure comparison remains unchanged.
