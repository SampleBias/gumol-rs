# POPC GPU explicit-pair correction follow-up

The original [protocol](POPC_AMBER_GPU_PROTOCOL.md) failed on the first total
force component. Investigation found that the GPU pair correction used
bond-path restrictions but ignored Amber's explicit per-pair Lennard-Jones
scales. Apply those indexed scales with the CPU's `pair_scale` semantics,
include explicit pairs in the candidate set, and invalidate the correction
cache after scale changes. Test those cases independently on the device.

Repeat the exact original static comparison and acceptance limits on the same
configuration after the correction, preserving the original failed report.
This is a diagnostic follow-up on an already observed state, not an untouched
confirmation. Its limitations are those of the original protocol.
