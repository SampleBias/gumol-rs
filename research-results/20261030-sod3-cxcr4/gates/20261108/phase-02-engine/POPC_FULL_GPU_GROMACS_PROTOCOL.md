# Full POPC GPU force comparison with the source GROMACS reference

After the [finer source-topology comparison](popc-source-gromacs-fine-followup.json)
passes, evaluate the same complete 32,512-atom Lipid21 POPC/water system on an
actual CUDA device. Use the same Amber input, coordinates, 1 nm cutoff,
order-6 PME, 0.05 nm target mesh spacing and requested 1e-9 accuracy. Enable
the neighbor list, require strict GPU mode, and assert one completed pair and
one Coulomb device evaluation with no fallback or error. Compare all GPU total
force components against both the retained Gumol CPU result and the finer,
independently configured original-topology GROMACS reference. Use
`1e-5 + 1e-7 |CPU|` kJ/mol/nm for GPU/CPU and the existing
`0.01 + 1e-4 |GROMACS|` kJ/mol/nm for GPU/reference comparisons.

Separately compare the GPU real-space-plus-CPU-reciprocal Coulomb energy,
every Coulomb force component, and all nine atomic virial components against
the CPU Coulomb solver using `1e-8 + 1e-8 |CPU|` in internal units. Require
finite data and an actual device result. Record input, source, binary and
reference hashes, device/driver, counters, elapsed time, peak process RSS and
any failure. Limit wall time to 240 seconds and use one CPU thread. CUDA needs
large virtual mappings, so there is no address-space cap; GPU VRAM use is not
measured by this protocol.

The force provider is hybrid: bonded terms, exception corrections, virials,
and PME reciprocal work run on the CPU. A pass is one static full POPC state,
not independent membrane preparations, a full GPU energy or pressure check,
dynamic or ensemble validation, WALP23, production throughput, or a hardware
selection.
