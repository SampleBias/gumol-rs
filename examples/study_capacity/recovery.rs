use std::{collections::BTreeMap, num::NonZeroU64, path::Path};

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

use super::{Construct, Result, Source, Workload};

const INVENTORY: Source = Source {
    path: "research-results/20261030-sod3-cxcr4/gates/20261125/phase-07-capacity/recovery-inventory.json",
    sha256: "9563b374e3ee221459848da0868d826093d44e78cfb9bf37e2f09a0d2d7ee831",
};

#[derive(Deserialize)]
struct Segment {
    input_snapshot_bytes: u64,
    file_bytes: FileSizes,
}

#[derive(Deserialize)]
struct FileSizes {
    #[serde(rename = "checkpoint.json")]
    checkpoint: u64,
    #[serde(rename = "system.prmtop")]
    topology: u64,
    #[serde(rename = "system.inpcrd")]
    coordinates: u64,
    selections: u64,
}

impl FileSizes {
    fn analysis_inputs(&self) -> u64 {
        self.topology + self.coordinates + self.selections
    }
}

#[derive(Deserialize)]
struct Chain {
    segments: Vec<Segment>,
}

#[derive(Deserialize)]
struct Inventory {
    cases: BTreeMap<String, Chain>,
    failed_attempt: FailedAttempt,
}

#[derive(Deserialize)]
struct FailedAttempt {
    total_bytes: u64,
}

#[derive(Serialize)]
pub(super) struct Retention {
    pub segment_frames: NonZeroU64,
    pub backup_copies: u64,
}

impl Retention {
    pub(super) fn project(&self, root: &Path, model: &Construct) -> Result<Value> {
        let inventory: Inventory = serde_json::from_str(&INVENTORY.read(root)?)?;
        let segments = inventory.cases.values().flat_map(|chain| &chain.segments);
        let snapshot = segments
            .clone()
            .map(|s| s.input_snapshot_bytes)
            .max()
            .ok_or("empty inventory")?;
        let analysis_inputs = segments
            .clone()
            .map(|s| s.file_bytes.analysis_inputs())
            .max()
            .ok_or("empty inventory")?;
        let checkpoint =
            segments.map(|s| s.file_bytes.checkpoint).max().ok_or("empty inventory")?;
        Ok(json!({
            "construct": "CXCR4_E343D", "basis": INVENTORY, "retention": self,
            "observed_max_input_snapshot_bytes": snapshot,
            "observed_max_checkpoint_bytes": checkpoint,
            "observed_failed_parent_attempt_bytes": inventory.failed_attempt.total_bytes,
            "pilot": self.stage(&model.pilot, snapshot, checkpoint, analysis_inputs)?,
            "screen": self.stage(&model.screen, snapshot, checkpoint, analysis_inputs)?,
            "excluded": ["per-step samples, manifests and other logs", "failed attempts",
                "equilibration", "analysis and scratch files", "filesystem overhead"],
        }))
    }

    fn stage(
        &self,
        work: &Workload,
        snapshot: u64,
        checkpoint: u64,
        analysis_inputs: u64,
    ) -> Result<Value> {
        // All replicas within a stage of this pinned matrix have equal duration.
        let frames = work.scheduled_frames / work.replicas;
        let segments_per_replica = frames.div_ceil(self.segment_frames.get());
        let segments = work.replicas * segments_per_replica;
        let snapshots = segments * snapshot;
        let checkpoints = segments * checkpoint;
        let parents = (segments - work.replicas) * checkpoint;
        let single_copy = work.trr_bytes + snapshots + checkpoints + parents;
        let backup =
            single_copy.checked_mul(self.backup_copies).ok_or("backup bytes exceed u64")?;
        let retained = single_copy.checked_add(backup).ok_or("retained bytes exceed u64")?;
        Ok(json!({
            "replicas": work.replicas, "segments_per_replica": segments_per_replica, "segments": segments,
            "trr_bytes": work.trr_bytes, "input_snapshot_bytes": snapshots, "checkpoint_bytes": checkpoints,
            "parent_checkpoint_bytes": parents, "one_copy_subtotal_bytes": single_copy,
            "additional_backup_subtotal_bytes": backup, "retained_subtotal_bytes": retained,
            "one_replica_restore_subtotal_bytes": single_copy / work.replicas,
            "one_replica_analysis_input_staging_bytes": work.trr_bytes / work.replicas + analysis_inputs,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn partial_segments_round_up_per_replica_and_parent_copies_start_at_second() -> Result<()> {
        let work = Workload {
            replicas: 3,
            scheduled_frames: 15,
            trr_bytes: 1500,
            ..Default::default()
        };
        let retention = Retention {
            segment_frames: NonZeroU64::new(4).unwrap(),
            backup_copies: 2,
        };
        let cost = retention.stage(&work, 12, 10, 7)?;
        assert_eq!(cost["segments"], 6);
        assert_eq!(cost["input_snapshot_bytes"], 72);
        assert_eq!(cost["checkpoint_bytes"], 60);
        assert_eq!(cost["parent_checkpoint_bytes"], 30);
        assert_eq!(cost["retained_subtotal_bytes"], 4986);
        assert_eq!(cost["one_replica_restore_subtotal_bytes"], 554);
        assert_eq!(cost["one_replica_analysis_input_staging_bytes"], 507);
        Ok(())
    }

    #[test]
    fn single_segment_and_copy_overflow() -> Result<()> {
        let work = Workload {
            replicas: 1,
            scheduled_frames: 5,
            trr_bytes: 100,
            ..Default::default()
        };
        let mut retention = Retention {
            segment_frames: NonZeroU64::MAX,
            backup_copies: 0,
        };
        let cost = retention.stage(&work, 4, 6, 3)?;
        assert_eq!(cost["parent_checkpoint_bytes"], 0);
        assert_eq!(cost["retained_subtotal_bytes"], 110);
        retention.backup_copies = u64::MAX;
        assert!(retention.stage(&work, 4, 6, 3).is_err());
        Ok(())
    }
}
