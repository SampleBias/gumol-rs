// Gumol - GPU-Accelerated Radiation Simulation Engine
// Copyright (C) Gumol's contributors — BSD license

//! GPU profile configuration for different NVIDIA architectures.
//!
//! Profiles optimize kernel launch parameters (block size, thresholds) for
//! specific GPU models. Use [`GpuProfile::gtx_1050`] for GTX 1050 (Pascal),
//! [`GpuProfile::rtx_3050_ti`] for RTX 3050 Ti (Turing), or create custom
//! profiles via [`GpuProfile::custom`].
//!
//! ## Selecting a profile by name
//!
//! For CLI/TOML integration, use [`GpuProfile::from_name`] with one of the
//! names returned by [`GpuProfile::available_names`].
//!
//! ## Floating-point precision
//!
//! All CUDA kernels compile and run in **FP64** so GPU pair forces agree with
//! the CPU reference path. The [`GpuProfile::prefer_fp32`] field is reserved for
//! a future mixed-precision kernel path and currently has **no effect** on
//! kernel selection or compilation.

/// GPU profile with architecture-specific optimization parameters.
#[derive(Clone, Debug, PartialEq)]
pub struct GpuProfile {
    /// Human-readable name (e.g. "GTX 1050", "RTX 3050 Ti")
    pub name: String,

    /// CUDA compute capability (e.g. 61 for Pascal, 75 for Turing)
    /// Used for PTX compilation: "compute_XX"
    pub compute_capability: u8,

    /// Thread block size for kernel launches (x dimension).
    /// Smaller values (128-256) for older GPUs with fewer cores.
    pub block_size: u32,

    /// Minimum number of atoms to use GPU path.
    /// Below this threshold, CPU overhead dominates.
    pub min_atoms_for_gpu: usize,

    /// Maximum atoms to allocate on GPU (memory limit).
    /// Approximate; actual limit depends on VRAM.
    pub max_atoms: usize,

    /// Reserved for future mixed-precision kernels.
    ///
    /// All current kernels use FP64 regardless of this flag, to preserve
    /// numerical agreement with the CPU force field. Setting this to `true`
    /// does not change kernel selection or compilation today.
    pub prefer_fp32: bool,
}

impl std::fmt::Display for GpuProfile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} (compute_{}, FP64, {} threads/block)",
            self.name, self.compute_capability, self.block_size
        )
    }
}

impl GpuProfile {
    /// Profile optimized for GTX 1050 (Pascal, compute capability 6.1).
    ///
    /// Hardware assumptions: 640 CUDA cores, 2–4 GB GDDR5 VRAM, block size 128
    /// tuned for Pascal's 128-thread warp scheduling. Minimum 1000 atoms before
    /// the GPU path is selected (host transfer overhead dominates below that).
    pub fn gtx_1050() -> Self {
        Self {
            name: "GTX 1050".to_string(),
            compute_capability: 61,
            block_size: 128,
            min_atoms_for_gpu: 1000,
            max_atoms: 50_000,
            prefer_fp32: false,
        }
    }

    /// Profile optimized for GTX 1050 Ti (Pascal, compute capability 6.1).
    ///
    /// Hardware assumptions: 768 CUDA cores, 4 GB GDDR5 VRAM. Same Pascal
    /// architecture as the GTX 1050 but with slightly more headroom, so the
    /// GPU threshold is lowered to 800 atoms.
    pub fn gtx_1050_ti() -> Self {
        Self {
            name: "GTX 1050 Ti".to_string(),
            compute_capability: 61,
            block_size: 128,
            min_atoms_for_gpu: 800,
            max_atoms: 50_000,
            prefer_fp32: false,
        }
    }

    /// Profile optimized for RTX 3050 Ti (Turing, compute capability 7.5).
    ///
    /// Hardware assumptions: ~2560 CUDA cores, 4–8 GB GDDR6 VRAM, block size 256
    /// for Turing's improved occupancy. Lower atom threshold (500) reflects faster
    /// PCIe transfer relative to compute on mid-range Turing parts.
    pub fn rtx_3050_ti() -> Self {
        Self {
            name: "RTX 3050 Ti".to_string(),
            compute_capability: 75,
            block_size: 256,
            min_atoms_for_gpu: 500,
            max_atoms: 200_000,
            prefer_fp32: false,
        }
    }

    /// Profile for RTX 3060 and similar (Ampere, compute capability 8.6).
    ///
    /// Hardware assumptions: ~3584 CUDA cores, 8–12 GB GDDR6 VRAM, block size 256.
    /// Higher `max_atoms` (500 000) reflects Ampere's larger framebuffer.
    pub fn rtx_3060() -> Self {
        Self {
            name: "RTX 3060".to_string(),
            compute_capability: 86,
            block_size: 256,
            min_atoms_for_gpu: 500,
            max_atoms: 500_000,
            prefer_fp32: false,
        }
    }

    /// Profile for RTX 4090 and high-end Ada Lovelace (compute capability 8.9).
    ///
    /// Hardware assumptions: ~16384 CUDA cores, 24 GB GDDR6X VRAM, block size 256.
    /// `max_atoms` set to 1 000 000 for large-scale benchmarks on datacenter-class
    /// consumer hardware.
    pub fn rtx_4090() -> Self {
        Self {
            name: "RTX 4090".to_string(),
            compute_capability: 89,
            block_size: 256,
            min_atoms_for_gpu: 500,
            max_atoms: 1_000_000,
            prefer_fp32: false,
        }
    }

    /// NVIDIA L4 / L40S (Ada Lovelace datacenter, compute capability 8.9), FP64 baseline.
    pub fn l4() -> Self {
        Self::custom("L4")
            .compute_capability(89)
            .block_size(256)
            .min_atoms_for_gpu(500)
            .max_atoms(1_000_000)
            .build()
    }

    /// NVIDIA A100 (Ampere GA100, compute capability 8.0), FP64 baseline.
    pub fn a100() -> Self {
        Self::custom("A100")
            .compute_capability(80)
            .block_size(256)
            .min_atoms_for_gpu(1000)
            .max_atoms(2_000_000)
            .build()
    }

    /// NVIDIA H100 (Hopper, compute capability 9.0), FP64 baseline.
    pub fn h100() -> Self {
        Self::custom("H100")
            .compute_capability(90)
            .block_size(256)
            .min_atoms_for_gpu(1000)
            .max_atoms(2_000_000)
            .build()
    }

    /// NVIDIA RTX PRO 6000 Blackwell (compute capability 12.0), 96 GB VRAM FP64 baseline.
    pub fn rtx_pro_6000() -> Self {
        Self::custom("RTX PRO 6000")
            .compute_capability(120)
            .block_size(256)
            .min_atoms_for_gpu(500)
            .max_atoms(2_000_000)
            .build()
    }

    /// Look up a preset profile by name (case-insensitive).
    ///
    /// Accepts preset identifiers such as `"gtx_1050"`, `"rtx_3050_ti"`, and
    /// architecture aliases like `"turing"` (maps to [`Self::rtx_3050_ti`]).
    ///
    /// Returns `None` for unknown names. See [`Self::available_names`] for the
    /// full list of accepted identifiers.
    pub fn from_name(name: &str) -> Option<Self> {
        match name.trim().to_ascii_lowercase().as_str() {
            "gtx_1050" | "gtx1050" | "1050" | "pascal" => Some(Self::gtx_1050()),
            "gtx_1050_ti" | "gtx1050ti" | "1050ti" => Some(Self::gtx_1050_ti()),
            "rtx_3050_ti" | "rtx3050ti" | "3050ti" | "turing" => Some(Self::rtx_3050_ti()),
            "rtx_3060" | "rtx3060" | "3060" | "ampere" => Some(Self::rtx_3060()),
            "rtx_4090" | "rtx4090" | "4090" | "ada" => Some(Self::rtx_4090()),
            "l4" | "l40s" => Some(Self::l4()),
            "a100" => Some(Self::a100()),
            "h100" | "hopper" => Some(Self::h100()),
            "rtx_pro_6000" | "rtxpro6000" | "blackwell" => Some(Self::rtx_pro_6000()),
            _ => None,
        }
    }

    /// Return all preset names accepted by [`Self::from_name`].
    ///
    /// Useful for error messages and TOML validation (see Dev 07 CLI integration).
    pub fn available_names() -> &'static [&'static str] {
        &[
            "gtx_1050",
            "gtx_1050_ti",
            "rtx_3050_ti",
            "rtx_3060",
            "rtx_4090",
            "l4",
            "l40s",
            "pascal",
            "turing",
            "ampere",
            "ada",
            "a100",
            "h100",
            "hopper",
            "rtx_pro_6000",
            "blackwell",
        ]
    }

    /// Whether kernels for this profile use FP64 arithmetic.
    ///
    /// Currently always `true`: all CUDA kernels compile to double precision
    /// regardless of [`Self::prefer_fp32`].
    pub fn uses_fp64_kernels(&self) -> bool {
        true
    }

    /// Auto-detect profile from device compute capability.
    /// Unknown devices retain their actual architecture with conservative limits.
    pub fn from_compute_capability(major: i32, minor: i32) -> Self {
        let cc = (major * 10 + minor) as u8;
        match cc {
            61 => Self::gtx_1050(),
            75..=76 => Self::rtx_3050_ti(),
            86..=87 => Self::rtx_3060(),
            80 => Self::a100(),
            89 => Self::rtx_4090(),
            90 => Self::h100(),
            100 => Self::custom("Blackwell")
                .compute_capability(100)
                .block_size(256)
                .min_atoms_for_gpu(1000)
                .max_atoms(2_000_000)
                .build(),
            120 => Self::rtx_pro_6000(),
            _ if cc >= 80 => Self::custom(format!("CUDA {major}.{minor}"))
                .compute_capability(cc)
                .block_size(256)
                .max_atoms(1_000_000)
                .build(),
            _ => Self::custom(format!("CUDA {major}.{minor}"))
                .compute_capability(cc)
                .block_size(128)
                .build(),
        }
    }

    /// Get the NVRTC architecture string for compilation (e.g. "compute_61")
    pub fn arch_string(&self) -> String {
        format!("compute_{}", self.compute_capability)
    }

    /// Create a custom profile with builder-style API.
    pub fn custom(name: impl Into<String>) -> GpuProfileBuilder {
        GpuProfileBuilder::new(name)
    }
}

/// Builder for custom GPU profiles.
#[derive(Clone, Debug)]
pub struct GpuProfileBuilder {
    name: String,
    compute_capability: u8,
    block_size: u32,
    min_atoms_for_gpu: usize,
    max_atoms: usize,
    prefer_fp32: bool,
}

impl GpuProfileBuilder {
    fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            compute_capability: 61,
            block_size: 128,
            min_atoms_for_gpu: 1000,
            max_atoms: 50_000,
            prefer_fp32: false,
        }
    }

    /// Set compute capability (e.g. 61 for Pascal)
    pub fn compute_capability(mut self, cc: u8) -> Self {
        self.compute_capability = cc;
        self
    }

    /// Set block size for kernel launches
    pub fn block_size(mut self, size: u32) -> Self {
        self.block_size = size;
        self
    }

    /// Set minimum atoms to use GPU
    pub fn min_atoms_for_gpu(mut self, n: usize) -> Self {
        self.min_atoms_for_gpu = n;
        self
    }

    /// Set maximum atoms (memory limit)
    pub fn max_atoms(mut self, n: usize) -> Self {
        self.max_atoms = n;
        self
    }

    /// Set FP32 preference (reserved; no effect on current kernels).
    pub fn prefer_fp32(mut self, f: bool) -> Self {
        self.prefer_fp32 = f;
        self
    }

    /// Build the profile
    pub fn build(self) -> GpuProfile {
        GpuProfile {
            name: self.name,
            compute_capability: self.compute_capability,
            block_size: self.block_size,
            min_atoms_for_gpu: self.min_atoms_for_gpu,
            max_atoms: self.max_atoms,
            prefer_fp32: self.prefer_fp32,
        }
    }
}

impl Default for GpuProfile {
    fn default() -> Self {
        Self::gtx_1050()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn from_name_maps_presets() {
        let gtx = GpuProfile::from_name("gtx_1050").unwrap();
        assert_eq!(gtx, GpuProfile::gtx_1050());

        let ti = GpuProfile::from_name("RTX_3050_TI").unwrap();
        assert_eq!(ti, GpuProfile::rtx_3050_ti());

        let turing = GpuProfile::from_name("turing").unwrap();
        assert_eq!(turing, GpuProfile::rtx_3050_ti());
    }

    #[test]
    fn from_name_unknown_returns_none() {
        assert!(GpuProfile::from_name("").is_none());
        assert!(GpuProfile::from_name("unknown_gpu").is_none());
        assert!(GpuProfile::from_name("rtx_5090").is_none());
    }

    #[test]
    fn available_names_includes_aliases() {
        let names = GpuProfile::available_names();
        assert!(names.contains(&"gtx_1050"));
        assert!(names.contains(&"turing"));
        assert!(names.contains(&"ampere"));
    }

    #[test]
    fn prefer_fp32_does_not_change_kernel_precision() {
        let fp32_profile = GpuProfile::custom("test").prefer_fp32(true).build();
        assert!(fp32_profile.prefer_fp32);
        assert!(fp32_profile.uses_fp64_kernels());
    }

    #[test]
    fn from_compute_capability_selects_preset() {
        assert_eq!(GpuProfile::from_compute_capability(6, 1), GpuProfile::gtx_1050());
        assert_eq!(GpuProfile::from_compute_capability(7, 5), GpuProfile::rtx_3050_ti());
        assert_eq!(GpuProfile::from_compute_capability(8, 0), GpuProfile::a100());
        assert_eq!(GpuProfile::from_compute_capability(9, 0), GpuProfile::h100());
        assert_eq!(GpuProfile::from_compute_capability(12, 0), GpuProfile::rtx_pro_6000());
        assert!(GpuProfile::from_compute_capability(12, 0).max_atoms >= 1_000_000);
        assert_eq!(GpuProfile::from_name("l4").unwrap().max_atoms, 1_000_000);
    }

    #[test]
    fn arch_string_matches_compute_capability() {
        let profile = GpuProfile::gtx_1050();
        assert_eq!(profile.arch_string(), "compute_61");
    }
}
