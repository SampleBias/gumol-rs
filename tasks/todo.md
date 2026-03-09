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
