# Cropped POPC post-constraint energy and force comparison

**All three targeted static comparisons passed.** The
[protocol](POPC_POSTCONSTRAINT_REFERENCE_PROTOCOL.md) used the same three
related 8,273-atom cropped POPC/water Amber configurations as earlier PME
work. Gumol's actual order-6 CPU PME/Amber path prepared 6,505 constraints,
saved the resulting coordinates, energy and forces, and completed one
monitored 0.1 fs molecular-scaling compatibility step per configuration.
OpenMM Reference independently evaluated the exact saved coordinates using
direct Ewald at requested accuracies 1e-9 and 1e-10.

All reference convergence and Gumol/reference comparisons met their
predeclared limits. The largest Gumol energy difference was 0.0414 kJ/mol
against limits near 0.991 kJ/mol. The largest force-component difference was
0.00310 kJ/mol/nm; none of the 24,819 force components per configuration
exceeded its component-specific limit. The two OpenMM reference accuracies
agreed to at most 1.07e-6 kJ/mol in energy and 5.46e-6 kJ/mol/nm per force
component. The [machine report](popc-postconstraint-reference.json) records
per-case comparisons, source/input/binary hashes, resource limits and run
measurements. Each Gumol run took 12.5–13.2 s and each reference run 5.7–8.9 s
on one CPU thread, under the stated 2 GiB and 120 s limits.

These three configurations are perturbations of one cropped preparation,
and both engines read the same Amber topology. The result therefore checks
independent force and energy evaluation on post-constraint coordinates; it
does not establish independent parameter conversion, virial or pressure,
longer membrane dynamics, a GPU path, WALP23, or production ensemble
validity. The earlier default-accuracy PME failure and POPC geometry result
remain recorded. Comparator tests verified energy and individual force
mismatch detection and rejection of malformed or nonfinite arrays.
