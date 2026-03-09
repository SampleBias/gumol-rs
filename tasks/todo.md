# Neighbor List Force Integration Tasks

## High Priority - Core Integration
- [ ] Implement NeighborListSource trait for System
- [ ] Add neighbor_list field to System struct
- [ ] Implement System::neighbor_list() getter and setter
- [ ] Create System::update_neighbor_list() method
- [ ] Update Forces::compute to use neighbor list when available

## High Priority - Force Computation
- [ ] Implement pair force computation using neighbor list pairs
- [ ] Handle bond/angle/dihedral forces (no changes needed)
- [ ] Handle coulomb and global potentials (no changes needed)
- [ ] Optimize memory access patterns in neighbor-based force loop
- [ ] Update virial computation to use neighbor list

## Medium Priority - Optimization
- [ ] Add automatic cutoff detection from maximum_cutoff()
- [ ] Implement skin-based update frequency tuning
- [ ] Track displacements for skin-based neighbor list updates
- [ ] Benchmark performance improvements

## Medium Priority - Testing
- [ ] Test force consistency with and without neighbor list
- [ ] Test energy consistency with and without neighbor list
- [ ] Test virial consistency with and without neighbor list
- [ ] Test neighbor list correctness for periodic systems
- [ ] Test neighbor list update logic

## Low Priority - Documentation
- [ ] Add documentation to neighbor list integration
- [ ] Add examples of neighbor list usage
- [ ] Document performance characteristics
- [ ] Update force computation documentation
