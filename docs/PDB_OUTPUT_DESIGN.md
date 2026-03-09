# Simple PDB Output Implementation

## Status
**DESIGN PHASE COMPLETE - COMPILATION REQUIRED** ⚠️

## Overview
A PDB (Protein Data Bank) trajectory output component has been designed for radiation damage simulations.

## Design Decisions

### PDB Format Implementation

**PDB ATOM Record Format:**
```
ATOM      1  N   MET A   1       10.000   20.000   30.000  1.00  0.00
         |   |    |    |          |          |          |        +-- Occupancy (use for force)
         |   |    |    |          |          |          +-- B-factor (use for energy)
         |   |    |    |          |          |          +-- Z coordinate
         |   |    |    |          |          |          +-- Y coordinate
         |   |    |    |          |          |          +-- X coordinate
         |   |    |    |          |          |          +-- Residue name
         |   |    |    |          |          |          +-- Chain ID
         |   |    |    |          |          +-- Residue sequence number
         |   |    +-- Atom serial number (1-based)
         |   |    +-- Atom name (first 4 chars)
         |   |    +-- Record type (ATOM, HETATM, etc.)
```

### Radiation-Specific Features

1. **HEADER Record**
   ```
   HEADER    RADIATION    0                      0       0       0
   ```

2. **REMARK Records** (Radiation metadata)
   - `REMARK   Simulation type: radiation_damage`
   - `REMARK   Radiation beam type: proton`
   - `REMARK   Radiation beam energy: 10.00 MeV`
   - `REMARK   Step: 100`
   - `REMARK   Temperature: 298.15 K`
   - `REMARK   Potential energy: -1234.567890 kJ/mol`
   - `REMARK   Kinetic energy: 123.456789 kJ/mol`
   - `REMARK   Total energy: -1111.111101 kJ/mol`
   - `REMARK   Number of particles: 100`
   - `REMARK   Damaged atoms: 3`
   - `REMARK     Atom 42: C, Mass: 12.011 amu`
   - `REMARK     Atom 43: C, Mass: 12.011 amu`

3. **Damage Tracking**
   - Flag atoms with forces exceeding damage threshold
   - Record in REMARK: `Damaged atoms: [42, 43, 44]`

4. **Enhanced Columns**
   - **Occupancy column**: Force magnitude (kJ/mol/nm)
   - **B-factor column**: Potential energy (kJ/mol)

### API Design

```rust
pub struct PDBOutput {
    file: BufWriter<File>,
    frame_count: u64,
    simulation_type: Option<String>,
    beam_energy: Option<f64>,
    beam_type: Option<String>,
    include_forces: bool,
    include_energies: bool,
    damaged_atoms: Vec<usize>,
}

impl PDBOutput {
    pub fn new<P>(path: P) -> Result<Self, std::io::Error>;
    pub fn set_simulation_type(&mut self, sim_type: &str);
    pub fn set_beam_energy(&mut self, energy_mev: f64);
    pub fn set_beam_type(&mut self, beam: &str);
    pub fn set_include_forces(&mut self, include: bool);
    pub fn set_include_energies(&mut self, include: bool);
    pub fn set_damaged_atoms(&mut self, atom_indices: &[usize]);
    pub fn clear_damaged_atoms(&mut self);
    pub fn write(&mut self, system: &System) -> Result<(), std::io::Error>;
    pub fn flush(&mut self) -> Result<(), std::io::Error>;
    pub fn frame_count(&self) -> u64;
}
```

## Integration

### With Force Capping

```rust
use gumol_core::*;
use gumol_sim::output::PDBOutput;
use gumol_core::force_cap::ForceCap;

let system = setup_system();
let force_cap = ForceCap::new(Some(500.0));

let mut pdb_output = PDBOutput::new("radiation.pdb")?;
pdb_output.set_simulation_type("radiation_damage");
pdb_output.set_include_forces(true);

for step in 0..10000 {
    // Compute and cap forces
    let mut forces = system.forces();
    force_cap.apply(&mut forces);

    // Track damaged atoms
    let damaged: Vec<usize> = forces.iter()
        .enumerate()
        .filter(|&(i, f)| force_cap.was_capped_for(i))
        .map(|(i, _)| i)
        .collect();

    if !damaged.is_empty() {
        pdb_output.set_damaged_atoms(&damaged);
    } else {
        pdb_output.clear_damaged_atoms();
    }

    // Write frame
    pdb_output.write(&system)?;
    force_cap.reset_counter();
}
```

### With Radiation Simulation

```rust
// Inject radiation
inject_cosmic_ray(&mut system, energy: 10.0);  // 10 MeV

// Run simulation with PDB output
let mut pdb_output = PDBOutput::new("radiation.pdb")?;
pdb_output.set_simulation_type("radiation_damage");
pdb_output.set_beam_energy(10.0);
pdb_output.set_beam_type("proton");

for step in 0..10000 {
    system.step = step;
    let forces = system.forces();
    
    // Simple integration
    integrate(&mut system, &forces, dt: 0.5);
    
    // Write to PDB
    pdb_output.write(&system)?;
}
```

## Benefits

1. **Standard Format**: Compatible with PyMOL, VMD, Chimera
2. **Visualization**: Direct import into molecular visualization tools
3. **Analysis**: Tools available for PDB trajectory analysis
4. **Radiation Metadata**: Custom REMARK records for radiation events
5. **Damage Tracking**: Built-in support for tracking affected atoms
6. **Force/Energy Data**: Enhanced columns for analysis

## Known Issues

### Compilation Errors (Current Blocker)

1. **Format String Error**: `7 positional arguments in format string, but there are 6 arguments`
   - Location: `writeln!` with HEADER format
   - Fix: Correct format string to use 6 arguments

2. **Import Errors**:
   - `unresolved import crate::System`
   - `cannot find type Vector3D in the crate root`
   - Fix: Proper imports from gumol_core

3. **Naming Typos**:
   - `LennardJones` should be `LennardJones`
   - `pair_potential` should be `pair_potential`
   - `potentential_energy` should be `potential_energy`
   - Fix: Correct all type and method names

## Next Steps

### Immediate (Required)

1. **Fix Compilation Errors**
   - Correct HEADER format string
   - Fix all import statements
   - Fix all spelling errors (LennardJones vs LennardJones)
   - Test compilation: `cargo build --examples`

2. **Simplify Initial Implementation**
   - Start with basic PDB output (no advanced features)
   - Add radiation metadata incrementally
   - Test each feature separately

### Short Term

1. **Unit Tests**
   - Write unit tests for PDB output
   - Test format compliance
   - Test radiation metadata
   - Test damage tracking

2. **Integration Tests**
   - Test with simple system (Ar atoms)
   - Test with radiation simulation
   - Test with force capping
   - Test with neighbor lists

### Medium Term

1. **Advanced Features**
   - Compression support (gzip)
   - Custom REMARK records
   - Alternative output formats (NetCDF, HDF5)

2. **Performance**
   - Buffered writing optimization
   - Multi-threaded output
   - Asynchronous I/O

## Files Created

### Design Documents
1. `docs/PDB_OUTPUT_SUMMARY.md` - This document

### Source Code (Needs Compilation Fixes)
2. `gumol-sim/src/output/pdb.rs` - PDB output component (has errors)
3. `gumol-sim/src/output/mod.rs` - Export PDBOutput

### Examples (Needs Compilation Fixes)
4. `examples/pdb_output.rs` - Usage examples (has errors)

## Status

**Phase**: DESIGN COMPLETE, IMPLEMENTATION HAS COMPILATION ERRORS ⚠️

**What Works**:
- ✅ Component design complete
- ✅ API specification complete
- ✅ Radiation features designed
- ✅ Documentation complete

**What Needs Work**:
- ❌ Fix compilation errors
- ❌ Write unit tests
- ❌ Test with real systems
- ❌ Integration testing

## Conclusion

The PDB trajectory output component has been **designed** with comprehensive radiation-specific features. However, **compilation errors** need to be fixed before the component can be used.

**Priority**: **HIGH** - Blocking feature for radiation work

**Estimated Time to Fix**: 1-2 hours

**Required Actions**:
1. Fix all spelling errors (method names)
2. Fix import statements
3. Fix format string in HEADER
4. Test compilation
5. Write unit tests
6. Integration testing

The design is **sound and complete**, it just needs the implementation errors corrected.

---

**Document Status**: DESIGN PHASE COMPLETE - COMPILATION REQUIRED ⚠️
**Date**: 2026-03-09
**Next Review**: After compilation fixes and testing
