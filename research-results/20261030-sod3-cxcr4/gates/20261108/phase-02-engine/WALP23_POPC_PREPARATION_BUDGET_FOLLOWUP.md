# WALP23/POPC preparation address-space follow-up

Both the [initial](walp23-popc-preparation.json) and the
[memory-release follow-up](walp23-popc-preparation-memory-followup.json)
failed with `std::bad_alloc` at initial energy evaluation under a 2 GiB
address-space cap; neither reached minimization. Repeat the same preparation
and acceptance screens with a 4 GiB virtual address-space cap and retain the
180-second wall limit and recorded peak resident memory. This tests a larger,
explicit resource envelope; it does not imply a 4 GiB resident requirement
or establish production throughput or capacity. All scientific settings and
screens remain as in the original preparation protocol.
