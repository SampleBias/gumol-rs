// Gumol — BSD license
use gumol_gpu::GpuAccelerator;
use serde_json::{json, Value};

/// Query visible CUDA device metadata via `nvidia-smi` and lift `max_atoms` for bound inputs.
#[allow(dead_code)]
pub(super) fn configure_any_gpu(
    accelerator: &mut GpuAccelerator,
    atoms: usize,
    expected_substring: Option<&str>,
    min_memory_mib: usize,
) -> Result<Value, Box<dyn std::error::Error>> {
    let query = std::process::Command::new("nvidia-smi")
        .args([
            "--query-gpu=name,memory.total,compute_cap",
            "--format=csv,noheader,nounits",
        ])
        .output()?;
    let devices = std::str::from_utf8(&query.stdout)?.trim();
    if !query.status.success() || devices.is_empty() {
        return Err("nvidia-smi failed to report a visible CUDA device".into());
    }
    let first_line = devices.lines().next().ok_or("no visible CUDA device")?;
    let fields = first_line.split(',').map(str::trim).collect::<Vec<_>>();
    let [model, memory, capability] = fields.as_slice() else {
        return Err("missing GPU model, memory or compute capability".into());
    };
    let memory_mib: usize = memory.parse()?;
    if memory_mib < min_memory_mib {
        return Err(
            format!("GPU memory {memory_mib} MiB is below required {min_memory_mib} MiB").into()
        );
    }
    if let Some(expected) = expected_substring {
        if !model.to_ascii_lowercase().contains(&expected.to_ascii_lowercase()) {
            return Err(format!("expected GPU matching '{expected}', found '{model}'").into());
        }
    }
    let mut profile = accelerator.profile().clone();
    profile.max_atoms = profile.max_atoms.max(atoms);
    let cc = profile.compute_capability;
    accelerator.set_profile(profile);
    Ok(json!({
        "model": model,
        "memory_MiB": memory_mib,
        "compute_cap_reported": capability,
        "compute_capability": cc,
        "max_atoms": accelerator.profile().max_atoms,
        "rayon_threads": rayon::current_num_threads(),
        "coulomb_neighbors_feature": cfg!(feature = "gpu-coulomb-neighbors") || cfg!(feature = "gpu")
    }))
}

/// Raise the device capacity for this bound input after checking the intended study host.
#[allow(dead_code)]
pub(super) fn configure(
    accelerator: &mut GpuAccelerator,
    atoms: usize,
) -> Result<Value, Box<dyn std::error::Error>> {
    let query = std::process::Command::new("nvidia-smi")
        .args([
            "--query-gpu=name,memory.total,compute_cap",
            "--format=csv,noheader,nounits",
        ])
        .output()?;
    let devices = std::str::from_utf8(&query.stdout)?.trim();
    if !query.status.success() || devices.lines().count() != 1 {
        return Err("profile requires one visible RTX PRO 6000".into());
    }
    let fields = devices.split(',').map(str::trim).collect::<Vec<_>>();
    let [model, memory, capability] = fields.as_slice() else {
        return Err("missing GPU model, memory or compute capability".into());
    };
    let memory_mib: usize = memory.parse()?;
    if !model.contains("RTX PRO 6000 Blackwell")
        || memory_mib < 90000
        || *capability != "12.0"
        || accelerator.profile().compute_capability != 120
    {
        return Err("RTX PRO 6000 device, capacity or compute capability differs".into());
    }
    let mut profile = accelerator.profile().clone();
    profile.max_atoms = atoms;
    accelerator.set_profile(profile);
    Ok(json!({
        "model": model,
        "memory_MiB": memory_mib,
        "compute_capability": 120,
        "max_atoms": atoms,
        "coulomb_neighbors_feature": cfg!(feature = "gpu-coulomb-neighbors") || cfg!(feature = "gpu")
    }))
}
