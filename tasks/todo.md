# Neighbor List Force Integration Tasks

## High Priority - Core Integration
- [x] Implement NeighborListSource trait for System
- [x] Add neighbor_list field to System struct
- [x] Implement System::neighbor_list() getter and setter
- [x] Create System::update_neighbor_list() method
- [x] Update Forces::compute to use neighbor list when available

## High Priority - Force Computation
- [x] Implement pair force computation using neighbor list pairs
- [x] Handle bond/angle/dihedral forces (no changes needed)
- [x] Handle coulomb and global potentials (no changes needed)
- [x] Optimize memory access patterns in neighbor-based force loop
- [x] Update virial computation to use neighbor list

## Medium Priority - Optimization
- [x] Add automatic cutoff detection from maximum_cutoff()
- [ ] Implement skin-based update frequency tuning
- [ ] Track displacements for skin-based neighbor list updates
- [ ] Benchmark performance improvements

## Medium Priority - Testing
- [x] Test neighbor list unit tests (creation, simple, update_frequency)
- [ ] Test force consistency with and without neighbor list
- [ ] Test energy consistency with and without neighbor list
- [ ] Test virial consistency with and without neighbor list
- [ ] Test neighbor list correctness for periodic systems
- [ ] Test neighbor list update logic

## Low Priority - Documentation
- [x] Add documentation to neighbor list integration
- [ ] Add examples of neighbor list usage
- [ ] Document performance characteristics
- [ ] Update force computation documentation

---

## High Priority - GPU Neighbor List Integration
- [x] Design GPU memory layout for neighbor list data structures
- [x] Implement cell-linked list construction on GPU
- [x] Create CUDA kernel for neighbor list building
- [x] Implement neighbor pair iteration in GPU kernel
- [x] Add neighbor list data to GpuSystemState
- [x] Update GpuAccelerator to use neighbor lists
- [x] Update dispatcher to check for neighbor list support

## Medium Priority - GPU Neighbor List Optimization
- [ ] Implement shared memory for cell data
- [ ] Optimize memory access patterns for neighbor pairs
- [ ] Add neighbor list update frequency logic for GPU
- [ ] Implement skin-based updates on GPU
- [ ] Benchmark GPU performance with vs without neighbor lists

## Medium Priority - GPU Testing
- [ ] Test GPU neighbor list correctness
- [ ] Test GPU forces match CPU forces with neighbor list
- [ ] Test GPU energy consistency
- [ ] Profile GPU memory usage with neighbor lists
- [ ] Test periodic boundary conditions with GPU neighbor lists

## Low Priority - GPU Documentation
- [ ] Document GPU neighbor list algorithm
- [ ] Add GPU neighbor list usage examples
- [ ] Document GPU memory requirements

---

## New Session - 2026-03-09 12:11
- [x] Review existing todo items
- [x] Identify new requirements
- [x] Update task priorities
- [x] Add session-specific tasks

*Session started: 2026-03-09 12:11*
*Current session: GPU neighbor list implementation*