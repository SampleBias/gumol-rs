# Water same-state force repeat: prospective protocol

The 2 fs same-binary trajectory repeats failed their predeclared short-replay
limits. Before hypothesizing a source-code cause, test whether independent
processes produce identical force and energy results at the initial static
water configuration. Run each of the two retained executables twice, using the
same recorded water topology, coordinates and 2 fs settings, one CPU thread,
the executable's existing `--static` mode and a new output directory. Verify
the original manifest and fixture and binary hashes before starting.

Within each binary, require exactly equal finite decoded position, box,
Cartesian force and potential-energy values, with 342 three-component
particles and a three-component box. Record maximum absolute differences,
output hashes, errors and the two pairwise pass/fail outcomes. Run each
process with a 120-second and 4 GiB limit. This deliberately strict diagnostic
is a reproducibility probe, not a physical accuracy tolerance. A difference
identifies variability at this initial configuration, not its cause; equality
does not exclude variability after integration or pressure moves. Preserve the
earlier trajectory failures regardless of this outcome.
