# WALP23/POPC preparation memory follow-up

The [first preparation attempt](walp23-popc-preparation.json) failed with
`std::bad_alloc` when evaluating its initial energy under the 2 GiB
address-space cap. It did not reach minimization. Preserve that attempt and
repeat the same settings and screens after releasing the ParmEd topology
object before building the OpenMM context; reload it only after the
minimization and geometry checks. The preparation protocol, time and memory
limits are otherwise unchanged. This is not evidence of production resource
requirements or membrane validation.
