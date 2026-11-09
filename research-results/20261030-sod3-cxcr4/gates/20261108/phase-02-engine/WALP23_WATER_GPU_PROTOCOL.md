# Capped WALP23/water GPU force check

After the [independent CPU comparison](walp23-water-xml-amber.json) passes,
evaluate the same 16,609-atom capped WALP23/TIP3P system on the CUDA device
with order-6 PME, 0.05 nm target spacing, requested 1e-9 accuracy and 1 nm
cutoff. Enable a neighbor list, require strict GPU mode, and require one pair
and one Coulomb evaluation with no fallback or error. Compare all GPU total
force components to the retained Gumol CPU result using
`1e-5 + 1e-7 |CPU|` kJ/mol/nm and to the independently parameterized,
converged OpenMM Reference direct-Ewald forces using the original
`0.01 + 1e-4 |reference|` kJ/mol/nm limit.

Separately compare the device real-space plus CPU reciprocal Coulomb energy,
every force component and all nine atomic virial components to the CPU
Coulomb solver using `1e-8 + 1e-8 |CPU|` in internal units. Record source,
reference, input and executable hashes, device identity, time and process
peak RSS. Use one CPU thread and a 240-second wall limit; no address-space
or GPU VRAM limit is measured. A passing result remains a single static,
water-only peptide fixture and does not validate WALP23 in a membrane,
ensemble sampling, full GPU energy or production settings.
