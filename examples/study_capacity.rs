// Gumol — BSD license
//! Project one copy of the Phase 7 trajectory workload from the versioned study records.
use std::{collections::BTreeMap, error::Error, fs, num::NonZeroU64, path::Path};

use serde::Serialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

#[path = "study_capacity/pilot_io.rs"]
mod pilot_io;
#[path = "study_capacity/recovery.rs"]
mod recovery;
#[path = "support/study_frames.rs"]
mod study_frames;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

#[derive(Serialize)]
struct Source {
    path: &'static str,
    sha256: &'static str,
}

impl Source {
    fn read(&self, root: &Path) -> Result<String> {
        let path = root.join(self.path);
        let bytes = fs::read(&path).map_err(|err| format!("{}: {err}", path.display()))?;
        if format!("{:x}", Sha256::digest(&bytes)) != self.sha256 {
            return Err(format!("{} differs from the pinned planning input", path.display()).into());
        }
        Ok(String::from_utf8(bytes)?)
    }
}

const MATRIX: Source = Source {
    path: "docs/study-readiness/study-matrix-v0.1.csv",
    sha256: "80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0",
};
const SOD3: Source = Source {
    path:
        "research-results/20261030-sod3-cxcr4/gates/20261124/phase-05-recovery/local-closeout.json",
    sha256: "7555015c2bef0292978fd295d3a7723d3ca8f0568709fc75028e29d9a446209a",
};
const CXCR4: Source = Source {
    path: "research-results/20261030-sod3-cxcr4/gates/20261122/phase-04-cxcr4/membranes/panel-readback.json",
    sha256: "8131e8f2ca6372168e1a7d8fe3b81ca6582c58bcb3285d0d80e460c107d69843",
};
const FRAME_SPACING_PS: u64 = 10;
const TIMESTEP_FS: u64 = 2;
const LEAD_TOTAL_NS: u64 = 100;

fn frame_bytes(atoms: u64) -> u64 {
    // Single-precision periodic TRR: 84-byte header, 36-byte cell, xyz and velocity per atom.
    84 + 36 + 2 * 3 * 4 * atoms
}

fn model_atoms(model: &str, family: &str, sod3: &Value, cxcr4: &Value) -> Result<u64> {
    let count = match family {
        "SOD3" => {
            let label = if model == "SOD3_reference" {
                model.into()
            } else {
                format!("{model}_mature")
            };
            &sod3["sod3_static"]["cases"][label]["atoms"]
        }
        "CXCR4" => {
            let models = &cxcr4["models"];
            let first = &models[format!("{model}-41001")]["amber_readback"]["system_atoms"];
            let second = &models[format!("{model}-41002")]["amber_readback"]["system_atoms"];
            if first != second {
                return Err(format!("{model} requires start-specific sizing").into());
            }
            first
        }
        _ => return Err(format!("unknown family {family}").into()),
    };
    count
        .as_u64()
        .filter(|&n| n > 0)
        .ok_or_else(|| format!("missing atom count for {model}").into())
}

#[derive(Default, Serialize)]
struct Workload {
    replicas: u64,
    simulated_ns: u64,
    steps: u64,
    scheduled_frames: u64,
    trr_bytes: u64,
}

impl Workload {
    fn add_replica(&mut self, ns: u64, atoms: u64) {
        let frames = ns * 1000 / FRAME_SPACING_PS;
        self.replicas += 1;
        self.simulated_ns += ns;
        self.steps += ns * 1_000_000 / TIMESTEP_FS;
        self.scheduled_frames += frames;
        self.trr_bytes += frames * frame_bytes(atoms);
    }
}

#[derive(Serialize)]
struct Construct {
    atoms: u64,
    pilot: Workload,
    screen: Workload,
    additional_if_selected: Option<Workload>,
}

fn project(
    root: &Path,
    recovery: Option<recovery::Retention>,
    scratch: Option<&Path>,
) -> Result<Value> {
    let matrix = MATRIX.read(root)?;
    let sod3 = serde_json::from_str(&SOD3.read(root)?)?;
    let cxcr4 = serde_json::from_str(&CXCR4.read(root)?)?;
    let mut io_rows = Vec::new();
    let mut constructs = BTreeMap::new();
    let mut pilots = Workload::default();
    let mut screens = Workload::default();

    // The pinned v0.1 CSV has eleven unquoted fields and integer durations in ns.
    for line in matrix.lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        let &[stage, family, construct, role, temperature, replica, seed, _, _, _, ns] =
            fields.as_slice()
        else {
            return Err("invalid v0.1 matrix row".into());
        };
        let ns = ns.parse::<u64>()?;
        let label = format!("{family}_{construct}");
        let atoms = model_atoms(&label, family, &sod3, &cxcr4)?;
        let entry = constructs.entry(label).or_insert_with(|| Construct {
            atoms,
            pilot: Workload::default(),
            screen: Workload::default(),
            additional_if_selected: (role == "candidate").then(Workload::default),
        });
        match stage {
            "pilot" => {
                if let Some(scratch) = scratch {
                    let frames = ns * 1000 / FRAME_SPACING_PS;
                    io_rows.push(pilot_io::Trial {
                        construct: format!("{family}_{construct}"),
                        temperature_k: temperature.parse()?,
                        replica: replica.parse()?,
                        measurement: pilot_io::measure(scratch, atoms, frames, seed.parse()?)?,
                    });
                }
                pilots.add_replica(ns, entry.atoms);
                entry.pilot.add_replica(ns, entry.atoms);
            }
            "screen" => {
                screens.add_replica(ns, entry.atoms);
                entry.screen.add_replica(ns, entry.atoms);
                if let Some(extension) = &mut entry.additional_if_selected {
                    extension.add_replica(LEAD_TOTAL_NS - ns, entry.atoms);
                }
            }
            _ => return Err(format!("unknown stage {stage}").into()),
        }
    }
    let mut report = json!({
        "schema_version": 1, "kind": "phase7-trajectory-storage-plan",
        "sources": [MATRIX, SOD3, CXCR4],
        "assumptions": {"frame_spacing_ps": FRAME_SPACING_PS, "timestep_fs": TIMESTEP_FS,
            "trr_layout": "single-precision periodic positions and velocities", "copies": 1,
            "lead_total_ns_including_screen": LEAD_TOTAL_NS, "max_leads_per_family": 1},
        "excluded": ["preparation and equilibration", "checkpoints and logs", "failed attempts",
            "backup copies", "analysis and scratch files", "filesystem overhead"],
        "constructs": constructs, "pilot": pilots, "screen": screens
    });
    if scratch.is_some() {
        report["pilot_io"] = pilot_io::summarize(io_rows, &pilots)?;
    }
    if let Some(retention) = recovery {
        let comparator = constructs.get("CXCR4_E343D").ok_or("missing E343D comparator")?;
        report["recovery_scenario"] = retention.project(root, comparator)?;
    }
    Ok(report)
}

fn main() -> Result<()> {
    let args = clap::Command::new("study_capacity")
        .about("Project single-copy TRR storage for the pinned pilot and screen matrix")
        .arg(clap::Arg::new("repository").default_value("."))
        .arg(
            clap::Arg::new("segment-frames")
                .long("segment-frames")
                .value_name("N")
                .help("E343D recovery scenario: maximum scheduled frames per segment")
                .value_parser(clap::value_parser!(NonZeroU64))
                .requires("backup-copies"),
        )
        .arg(
            clap::Arg::new("backup-copies")
                .long("backup-copies")
                .value_name("N")
                .help("Additional full, uncompressed copies of retained E343D segments")
                .value_parser(clap::value_parser!(u64))
                .requires("segment-frames"),
        )
        .arg(
            clap::Arg::new("measure-pilot-io")
                .long("measure-pilot-io")
                .value_name("SCRATCH_DIRECTORY")
                .help("Write, back up, restore and verify synthetic TRRs for all pilot rows"),
        )
        .get_matches();
    let root = args.get_one::<String>("repository").ok_or("missing repository path")?;
    let retention = args
        .get_one::<NonZeroU64>("segment-frames")
        .zip(args.get_one::<u64>("backup-copies"))
        .map(|(&segment_frames, &backup_copies)| recovery::Retention {
            segment_frames,
            backup_copies,
        });
    let scratch = args.get_one::<String>("measure-pilot-io").map(Path::new);
    println!(
        "{}",
        serde_json::to_string_pretty(&project(Path::new(root), retention, scratch)?)?
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, OpenMode, Particle, System, TrajectoryBuilder, UnitCell};

    #[test]
    fn projection_matches_serialized_trajectory() -> Result<()> {
        let directory = tempfile::tempdir()?;
        for atoms in [1, 17] {
            let mut system = System::with_cell(UnitCell::cubic(32.));
            for _ in 0..atoms {
                system.add_molecule(Molecule::new(Particle::new("He")));
            }
            let path = directory.path().join(format!("{atoms}.trr"));
            let mut writer = TrajectoryBuilder::new().mode(OpenMode::Write).open(&path)?;
            for step in [5000, 10000] {
                system.step = step;
                writer.write_with_time(&system, Some((step * TIMESTEP_FS) as f64))?;
            }
            drop(writer);
            assert_eq!(fs::metadata(path)?.len(), 2 * frame_bytes(atoms));
        }
        Ok(())
    }

    #[test]
    fn matrix_totals_and_conditional_extensions() -> Result<()> {
        let plan = project(Path::new(env!("CARGO_MANIFEST_DIR")), None, None)?;
        assert_eq!(plan["pilot"]["trr_bytes"], 11_068_713_600_u64);
        assert_eq!(plan["screen"]["trr_bytes"], 1_106_801_280_000_u64);
        for (stage, replicas, ns, frames) in [("pilot", 16, 16, 1600), ("screen", 80, 1600, 160000)]
        {
            assert_eq!(plan[stage]["replicas"], replicas);
            assert_eq!(plan[stage]["simulated_ns"], ns);
            assert_eq!(plan[stage]["steps"], ns * 500_000);
            assert_eq!(plan[stage]["scheduled_frames"], frames);
        }
        let constructs = plan["constructs"].as_object().unwrap();
        assert_eq!(constructs.len(), 8);
        for (name, data) in constructs {
            let extension = &data["additional_if_selected"];
            if matches!(name.as_str(), "SOD3_C195S" | "SOD3_R213G" | "CXCR4_E343K" | "CXCR4_R334X")
            {
                assert_eq!(extension["simulated_ns"], 800);
                assert_eq!(extension["replicas"], 10);
                assert_eq!(extension["scheduled_frames"], 80000);
            } else {
                assert!(extension.is_null());
            }
        }
        Ok(())
    }

    #[test]
    fn rejects_changed_planning_input() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join(MATRIX.path);
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(path, "incomplete matrix")?;
        assert!(project(directory.path(), None, None)
            .unwrap_err()
            .to_string()
            .contains("differs from the pinned"));
        Ok(())
    }

    #[test]
    fn retention_scenario_uses_the_comparator_inventory() -> Result<()> {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        let policy = recovery::Retention {
            segment_frames: NonZeroU64::new(100).unwrap(),
            backup_copies: 1,
        };
        let plan = project(root, Some(policy), None)?;
        let recovery = &plan["recovery_scenario"];
        assert_eq!(recovery["construct"], "CXCR4_E343D");
        assert_eq!(recovery["pilot"]["retained_subtotal_bytes"], 6_303_186_840_u64);
        assert_eq!(recovery["screen"]["retained_subtotal_bytes"], 334_941_716_020_u64);
        assert_eq!(
            recovery["screen"]["trr_bytes"],
            plan["constructs"]["CXCR4_E343D"]["screen"]["trr_bytes"]
        );
        Ok(())
    }
}
