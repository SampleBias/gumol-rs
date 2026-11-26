// Gumol — BSD license
use gumol_gpu::GpuAccelerator;
use serde_json::{json, Value};

/// Raise the device capacity for this bound input after checking the intended study host.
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
        "coulomb_neighbors_feature": cfg!(feature = "gpu-coulomb-neighbors")
    }))
}
