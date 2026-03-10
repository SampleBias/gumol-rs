```
                        _   .-')                           
                       ( '.( OO )_                         
  ,----.    ,--. ,--.   ,--.   ,--.).-'),-----.  ,--.      
 '  .-./-') |  | |  |   |   `.'   |( OO'  .-.  ' |  |.-')  
 |  |_( O- )|  | | .-') |         |/   |  | |  | |  | OO ) 
 |  | .--, \|  |_|( OO )|  |'.'|  |\_) |  |\|  | |  |`-' | 
(|  | '. (_/|  | | `-' /|  |   |  |  \ |  | |  |(|  '---.' 
 |  '--'  |('  '-'(_.-' |  |   |  |   `'  '-'  ' |      |  
  `------'   `-----'    `--'   `--'     `-----'  `------'  
```

# Gumol - GPU-Accelerated Radiation Simulation Engine

Gumol is a GPU-accelerated molecular simulation engine designed for studying
the effects of ionizing radiation on biological systems, with particular focus
on Extracellular Superoxide Dismutase (EC-SOD) protection in space radiation
environments.

**Based on**: [Lumol](https://github.com/lumol-org/lumol) (BSD-3-Clause license)

## Overview

Gumol extends the flexible molecular simulation framework of Lumol with specialized
GPU acceleration and radiation-specific algorithms. The engine is designed to:

- Simulate radiation damage to DNA, proteins, and cell membranes
- Model EC-SOD protective mechanisms in space environments
- Provide high-performance computation through adaptive CPU/GPU acceleration
- Support radiation physics at the molecular level

## Key Features

- **Hybrid CPU/GPU Acceleration**: Automatic selection between CPU and GPU compute paths based on system size and characteristics
- **CUDA Support**: Optimized kernels for NVIDIA GPUs (Turing architecture and newer)
- **Radiation Physics**: Specialized algorithms for modeling ionizing radiation damage
- **Cell-Linked Lists**: O(N) neighbor list construction for efficient force calculations
- **Force Capping**: Prevents numerical instability during radiation damage events by limiting extreme forces
- **Radiation Track Modeling**: Bethe-Bloch energy deposition, particle types (proton, alpha, heavy ion, gamma, electron), angular straggling
- **Space Radiation Environments**: Pre-built GCR, SPE, trapped belt, and Mars surface models with dose-rate estimation and stochastic event sampling
- **Water Radiolysis & Radical Kinetics**: G-value radical generation with LET-dependent yields, SOD-catalyzed superoxide scavenging via Michaelis-Menten kinetics
- **EC-SOD CG Library**: Domain-level coarse-grained EC-SOD model with 7-bead monomers, tetramer assembly, active-site damage tracking, spatially-resolved protection metrics, and dose reduction factor estimation
- **Flexible Simulation**: Molecular dynamics (NVE, NVT, NPT), Monte Carlo, energy minimization

## Hardware Requirements

- **GPU**: NVIDIA GPU with CUDA support (GTX 1050 / Pascal 6.1 or newer)
  - GTX 1050: Supported, optimized profile available
  - GTX 1650 / Turing: Supported; use `GpuProfile::rtx_3050_ti()` (same Turing 7.5 architecture)
  - RTX 3050 Ti / Turing: Recommended for larger systems
- **CUDA**: Toolkit 11.0 or higher
- **CPU**: Multi-core processor for parallel CPU computation
- **Memory**: 8GB+ RAM recommended for large simulations

## Architecture

The Gumol engine uses an adaptive computation strategy:

- **GPU Path**: Homogeneous systems with >500 atoms, non-bonded force calculations, Lennard-Jones potentials
- **CPU Path**: Bonded interactions (bonds, angles, dihedrals), electrostatics (Ewald), small systems, integrators

### Key Components

- `gumol-core`: Core data structures, potentials, force computations, neighbor lists
- `gumol-sim`: Molecular dynamics, Monte Carlo, minimization, and radiation simulation
  - `radiation/cascade` -- PKA injection, cascade phases, damage analysis
  - `radiation/track` -- Radiation particle types, Bethe-Bloch track generation
  - `radiation/environment` -- Space radiation environments (GCR, SPE, trapped belt, Mars)
  - `radiation/radicals` -- Water radiolysis, radical inventory, SOD kinetics
  - `radiation/ecsod` -- EC-SOD CG model, damage tracking, protection metrics
- `gumol-input`: TOML-based input system for simulations
- `gumol-gpu`: CUDA kernels (NVRTC), GPU memory management, hardware profiles

## Installation

### Prerequisites

```bash
# Install CUDA toolkit 11.0+ (Linux)
sudo apt install nvidia-cuda-toolkit

# Verify installation
nvidia-smi
nvcc --version
```

### From Source

```bash
# Clone the repository
git clone https://github.com/SampleBias/gumol-rs.git
cd gumol-rs

# Build (CPU only)
cargo build --release

# Build with GPU support (requires CUDA toolkit)
cargo build --release --features gpu

# The binary will be at target/release/gumol
```

### GPU Profile Configuration

For different NVIDIA GPUs, use the appropriate profile:

```rust
use gumol_gpu::{GpuAccelerator, GpuProfile, GpuForceProvider};

// GTX 1050 (Pascal) - default for older GPUs
let profile = GpuProfile::gtx_1050();

// GTX 1650 / RTX 3050 Ti (Turing) - for Turing architecture GPUs
let profile = GpuProfile::rtx_3050_ti();

// Custom profile for your GPU
let profile = GpuProfile::custom("My GPU")
    .compute_capability(61)  // Pascal
    .block_size(128)
    .min_atoms_for_gpu(1000)
    .build();

let accelerator = GpuAccelerator::with_profile(profile)?;
system.set_force_provider(std::sync::Arc::new(GpuForceProvider::new(accelerator)));
```

### As a Library

Add to your `Cargo.toml`:

```toml
[dependencies]
gumol = { git = "https://github.com/SampleBias/gumol-rs" }
```

## Quick Start

### Command Line

```bash
# Run a simulation
gumol simulation.toml

# Run with GPU acceleration (if available)
gumol --gpu simulation.toml
```

### As a Library

```rust
use gumol_core::*;
use gumol_sim::*;
use gumol_input::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Load system from file
    let system = System::from_file("water.pdb")?;

    // Set up simulation
    let mut simulation = MolecularDynamics::new(
        VelocityVerlet::new(1.0), // timestep in fs
        BerendsenThermostat::new(300.0, 100.0) // temperature and coupling
    );

    // Run simulation
    simulation.run(&mut system, 10000)?;
    Ok(())
}
```

## Project Status

**Current Phase**: Pre-optimization (Version 0.1.0)

**Recent Bug Fixes**: The codebase has been comprehensively fixed for SIGFPE (Floating Point Exception) errors caused by division-by-zero edge cases. See [docs/SIGFPE_FIX.md](docs/SIGFPE_FIX.md) for complete details.

Roadmap:
- [x] Project setup and package renaming
- [x] SIGFPE division-by-zero protection implementation
- [x] Neighbor list system (cell-linked list)
- [x] GPU kernel infrastructure (cudarc/NVRTC, GpuAccelerator, GpuProfile, GpuForceProvider)
- [x] Radiation cascade simulation (PKA injection, electronic stopping, adaptive timestep, Wigner-Seitz damage analysis)
- [x] Radiation track & environment models (Bethe-Bloch tracks, space radiation environments, water radiolysis, radical kinetics with SOD scavenging)
- [x] EC-SOD coarse-grained library (domain-level CG model, CG force field, damage tracking, protection metrics, dose reduction factor)
- [ ] Performance optimization and benchmarking

## Contributing

Gumol is in active development. Contributions are welcome! Areas of interest:

- GPU kernel optimization
- Radiation physics algorithms
- EC-SOD model development
- Testing and validation
- Documentation

Please open an issue to discuss major changes before starting work.

## Documentation

Full documentation is available at: https://samplebias.github.io/gumol-rs

- User manual: Concepts, tutorials, and examples
- Input reference: TOML configuration guide
- API documentation: Library function reference

## License

This software is licensed under the BSD-3-Clause license (retained from Lumol).
See the [LICENSE](LICENSE) file for details.

## Acknowledgments

Gumol is a fork of [Lumol](https://github.com/lumol-org/lumol), maintained by
the Lumol development team. We thank them for the solid foundation they've
provided.

## Contact

- **Issues**: https://github.com/SampleBias/gumol-rs/issues
- **Discussions**: https://github.com/SampleBias/gumol-rs/discussions
