# Molecular-pressure duplicate virial removal

The experimental molecular-scaling branch evaluates `system.virial()` once
for an unused atomic-pressure value and a second time inside molecular stress.
Compute atomic kinetic stress and virial only in the atomic-scaling branch;
the molecular branch keeps its existing molecular-stress calculation and
timing. Preserve the previous source and binaries.

Repeat the four original 3,000-step molecular thermostat comparisons against
the same independent OpenMM references and limits. Repeat the ten-step
projected-temperature POPC GPU check with identical inputs, seed, settings,
device counters and 180-second wall bound. Require each saved POPC temperature
to agree with the previous run within 1e-7 K, each diagonal pressure within
1e-5 bar, each cell length within 1e-9 nm, and each scale within 1e-10.
Record per-run timing without interpreting this short run as production
throughput. Keep all previous results and physical limitations.
