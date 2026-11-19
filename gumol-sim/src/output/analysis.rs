// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Write selection-driven analysis during a simulation.
//!
//! The series is written as each frame is analyzed. RMSF and block means are
//! written when the simulation finishes. Fitted RMSF coordinates are accumulated
//! online; scalar summaries retain one aggregate per time block.
//! The Kabsch reference is the first frame this output sees.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use super::Output;
use crate::analysis::{
    fluctuation_frame, reference_frame, resolve, scalars, AnalysisPlan, ResolvedAnalysis,
    ResolvedFluctuation, ResolvedScalar, WholeMolecule, HBOND_MAX_DISTANCE, HBOND_MIN_ANGLE,
    PROBE_RADIUS,
};
use gumol_core::System;
use gumol_core::Vector3D;

/// Text report of the observables in an [`AnalysisPlan`].
pub struct AnalysisOutput {
    file: BufWriter<File>,
    path: PathBuf,
    plan: AnalysisPlan,
    resolved: Option<ResolvedAnalysis>,
    reference: Option<Vec<Vector3D>>,
    blocks: Vec<ScalarBlock>,
    samples: usize,
    present: Vec<usize>,
    fitted: Vec<FluctuationAccumulator>,
}

#[derive(Clone)]
struct ScalarBlock {
    bucket: usize,
    samples: usize,
    sums: Vec<f64>,
}

/// Online population variance of each fitted atom's three coordinates.
#[derive(Clone, Default)]
struct FluctuationAccumulator {
    count: usize,
    mean: Vec<Vector3D>,
    squared_deviation: Vec<f64>,
}

impl FluctuationAccumulator {
    fn add(&mut self, frame: &[Vector3D]) {
        if self.count == 0 {
            self.mean = vec![Vector3D::zero(); frame.len()];
            self.squared_deviation = vec![0.0; frame.len()];
        }
        assert_eq!(frame.len(), self.mean.len(), "RMSF frames have different atom counts");
        self.count += 1;
        let n = self.count as f64;
        for (index, position) in frame.iter().enumerate() {
            let delta = *position - self.mean[index];
            self.mean[index] += delta / n;
            self.squared_deviation[index] += delta.norm2() * ((n - 1.0) / n);
        }
    }

    fn values(&self) -> Vec<f64> {
        self.squared_deviation
            .iter()
            .map(|sum| (sum / self.count as f64).sqrt())
            .collect()
    }
}

impl AnalysisOutput {
    /// Create a report at `path`, replacing an existing file.
    pub fn new<P: AsRef<Path>>(
        path: P,
        plan: AnalysisPlan,
    ) -> Result<AnalysisOutput, std::io::Error> {
        let path = path.as_ref();
        Ok(AnalysisOutput {
            file: BufWriter::new(File::create(path)?),
            path: path.to_owned(),
            plan,
            resolved: None,
            reference: None,
            blocks: Vec::new(),
            samples: 0,
            present: Vec::new(),
            fitted: Vec::new(),
        })
    }

    /// Record the coordinate policy before setup. The caller must apply the
    /// same policy to every sampled frame; this annotation does not do so.
    pub fn note_whole_molecule(&mut self, policy: &WholeMolecule) {
        assert!(self.resolved.is_none(), "coordinate policy must be recorded before setup");
        write_output!(self, "{}", Self::whole_molecule_annotation(policy));
    }

    /// Format the report annotation corresponding to a reconstruction policy.
    pub fn whole_molecule_annotation(policy: &WholeMolecule) -> String {
        format!(
            "# coordinate_policy whole-molecule-orthorhombic-v1 molecule {} max_bond_A {} atoms {}",
            policy.molecule_id(),
            policy.max_bond(),
            policy.atom_indices().len()
        )
    }

    /// Record an assembly policy before setup. The caller must apply the
    /// identified policy to every sampled frame and verify the supplied hash.
    pub fn note_assembly(&mut self, root_atom: usize, components: usize, policy_sha256: &str) {
        assert!(self.resolved.is_none(), "coordinate policy must be recorded before setup");
        write_output!(self, "{}", Self::assembly_annotation(root_atom, components, policy_sha256));
    }

    /// Format a detached report annotation for a snapshotted assembly policy.
    pub fn assembly_annotation(root_atom: usize, components: usize, policy_sha256: &str) -> String {
        format!("# coordinate_policy anchored-assembly-orthorhombic-v1 root_atom {root_atom} components {components} policy_sha256 {policy_sha256}")
    }

    fn ensure(&mut self, system: &System) {
        if self.resolved.is_some() {
            return;
        }
        let resolved = resolve(&self.plan, system).unwrap_or_else(|err| {
            panic!("analysis selections do not match this system: {err}");
        });
        self.fitted = vec![FluctuationAccumulator::default(); resolved.fluctuations.len()];
        self.present = vec![0; resolved.scalars.len()];
        self.resolved = Some(resolved);
        self.write_header();
    }

    fn write_header(&mut self) {
        let Some(resolved) = &self.resolved else {
            return;
        };
        write_output!(self, "# gumol analysis");
        write_output!(
            self,
            "# rmsd and rmsf: Kabsch fit of the named atoms to the first analyzed frame"
        );
        write_output!(
            self,
            "# rmsf: root-mean-square distance of the fitted positions from their mean, angstrom"
        );
        write_output!(self, "# rg: mass-weighted radius of gyration, angstrom");
        write_output!(
            self,
            "# hbond: d(D-A) <= {HBOND_MAX_DISTANCE} A and angle D-H-A >= {HBOND_MIN_ANGLE} degrees; both heavy atoms are in the selection"
        );
        write_output!(
            self,
            "# sasa: Shrake-Rupley, probe {PROBE_RADIUS} A, Bondi organic radii, area of the selection, occlusion by every atom, angstrom^2"
        );
        write_output!(self, "# distance: minimum-image pair distance, angstrom");
        if resolved
            .scalars
            .iter()
            .any(|scalar| matches!(scalar, ResolvedScalar::HbondOccupancy { .. }))
        {
            write_output!(self, "# hbond_occupancy: explicit donor/hydrogen/acceptor; fraction of sampled frames satisfying the stated geometric criterion");
            write_output!(self, "# hbond_occupancy summary fields: name donor_index hydrogen_index acceptor_index present_frames sampled_frames fraction");
        }
        write_output!(
            self,
            "# block_fs {} timestep_fs {} ; block means are arithmetic and a short final block is kept",
            self.plan.block_fs,
            self.plan.timestep_fs
        );
        let mut header = String::from("# step time_ps");
        for column in &resolved.scalars {
            header.push(' ');
            header.push_str(scalar_name(column));
        }
        write_output!(self, "{header}");
    }
}

impl Output for AnalysisOutput {
    fn setup(&mut self, system: &System) {
        self.ensure(system);
    }

    fn write(&mut self, system: &System) {
        self.write_with_time(system, system.simulation_time_fs());
    }

    fn write_with_time(&mut self, system: &System, time_fs: Option<f64>) {
        let time_fs = time_fs.expect("analysis requires a known physical simulation time");
        self.write_at_time(system, time_fs);
    }

    fn finish(&mut self, system: &System) {
        self.finish_analysis(system);
    }
}

impl AnalysisOutput {
    fn write_at_time(&mut self, system: &System, time_fs: f64) {
        assert!(
            time_fs.is_finite() && time_fs >= 0.0,
            "analysis time must be finite and non-negative"
        );
        assert!(
            self.plan.block_fs.is_finite() && self.plan.block_fs > 0.0,
            "analysis block length must be positive"
        );
        self.ensure(system);
        let Some(resolved) = self.resolved.clone() else {
            return;
        };
        if self.reference.is_none() {
            self.reference = Some(reference_frame(system));
        }
        let reference = self.reference.clone().expect("reference was just stored");
        let values = scalars(system, &resolved, &reference).unwrap_or_else(|err| {
            panic!("analysis failed at step {}: {err}", system.step);
        });
        for (index, fluctuation) in resolved.fluctuations.iter().enumerate() {
            let fitted = fluctuation_frame(system, fluctuation, &reference).unwrap_or_else(|err| {
                panic!("RMSF fit failed at step {}: {err}", system.step);
            });
            self.fitted[index].add(&fitted);
        }
        self.samples += 1;
        if !values.is_empty() {
            let bucket = (time_fs / self.plan.block_fs).floor() as usize;
            if self.blocks.last().is_none_or(|block| block.bucket != bucket) {
                self.blocks.push(ScalarBlock {
                    bucket,
                    samples: 0,
                    sums: vec![0.0; values.len()],
                });
            }
            let block = self.blocks.last_mut().expect("block was just initialized");
            block.samples += 1;
            for (index, value) in values.iter().enumerate() {
                block.sums[index] += value;
                if value.to_bits() == 1.0_f64.to_bits() {
                    self.present[index] += 1;
                }
            }
        }
        let mut line = format!("{} {:.8}", system.step, time_fs / 1000.0);
        for value in &values {
            push_number(&mut line, *value);
        }
        write_output!(self, "{line}");
    }

    fn finish_analysis(&mut self, system: &System) {
        let Some(resolved) = self.resolved.clone() else {
            return;
        };
        let fitted = self.fitted.clone();
        for (fluctuation, samples) in resolved.fluctuations.iter().zip(fitted) {
            self.write_rmsf(system, fluctuation, &samples);
        }
        for (column, scalar) in resolved.scalars.iter().enumerate() {
            if let ResolvedScalar::HbondOccupancy {
                name,
                donor,
                hydrogen,
                acceptor,
            } = scalar
            {
                let total = self.samples;
                let present = self.present[column];
                let fraction = if total == 0 {
                    "NA".to_string()
                } else {
                    format!("{:.8}", present as f64 / total as f64)
                };
                write_output!(
                    self,
                    "# hbond_occupancy {} {} {} {} {} {} {}",
                    name,
                    donor,
                    hydrogen,
                    acceptor,
                    present,
                    total,
                    fraction
                );
            }
        }
        if resolved.scalars.is_empty() {
            write_output!(self, "# gumol analysis end");
            flush_output!(self);
            return;
        }
        assert!(
            self.plan.block_fs.is_finite() && self.plan.block_fs > 0.0,
            "analysis block length must be positive"
        );
        write_output!(self, "# blocks");
        let mut header = String::from("# block start_ps end_ps samples");
        for column in &resolved.scalars {
            header.push(' ');
            header.push_str(scalar_name(column));
        }
        write_output!(self, "{header}");
        let blocks = self.blocks.clone();
        for (index, block) in blocks.iter().enumerate() {
            let mut line = format!(
                "{index} {:.8} {:.8} {}",
                block.bucket as f64 * self.plan.block_fs / 1000.0,
                (block.bucket as f64 + 1.0) * self.plan.block_fs / 1000.0,
                block.samples
            );
            for sum in &block.sums {
                push_number(&mut line, *sum / block.samples as f64);
            }
            write_output!(self, "{line}");
        }
        write_output!(self, "# gumol analysis end");
        flush_output!(self);
    }
}

impl AnalysisOutput {
    fn write_rmsf(
        &mut self,
        system: &System,
        fluctuation: &ResolvedFluctuation,
        samples: &FluctuationAccumulator,
    ) {
        if samples.count == 0 {
            return;
        }
        let values = samples.values();
        write_output!(self, "# rmsf {} selection {}", fluctuation.name, fluctuation.selection);
        write_output!(self, "# index atom residue residue_number rmsf_A");
        for (offset, &index) in fluctuation.indices.iter().enumerate() {
            let (atom, residue, number) = label_of(system, index);
            write_output!(self, "{index} {atom} {residue} {number} {:.8}", values[offset]);
        }
    }
}

fn push_number(line: &mut String, value: f64) {
    let _ = std::fmt::Write::write_fmt(line, format_args!(" {value:.8}"));
}

fn scalar_name(column: &ResolvedScalar) -> &str {
    match column {
        ResolvedScalar::Rmsd { name, .. }
        | ResolvedScalar::Rg { name, .. }
        | ResolvedScalar::Sasa { name, .. }
        | ResolvedScalar::Hbonds { name, .. }
        | ResolvedScalar::HbondOccupancy { name, .. }
        | ResolvedScalar::Distance { name, .. } => name,
    }
}

fn label_of(system: &System, index: usize) -> (String, String, usize) {
    if let Some(label) = system.atom_labels().get(index) {
        let atom = if label.atom.is_empty() {
            system.particles().name[index].clone()
        } else {
            label.atom.clone()
        };
        return (atom, label.residue.clone(), label.residue_number);
    }
    (system.particles().name[index].clone(), String::new(), 0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{Observable, ObservableKind, SelectionQuery};
    use gumol_core::{Molecule, Particle, Vector3D};
    use std::io::Read;

    #[test]
    fn online_rmsf_matches_batch_calculation_without_retaining_frames() {
        let mut accumulator = FluctuationAccumulator::default();
        let mut frames = Vec::new();
        for step in 0..1000 {
            let t = f64::from(step) * 0.013;
            let frame = vec![
                Vector3D::new(10_000.0 + t.sin(), -20_000.0 + t.cos(), 3.0 + t / 10.0),
                Vector3D::new(t.cos(), 2.0 * t.sin(), -t.cos()),
            ];
            accumulator.add(&frame);
            frames.push(frame);
        }
        let reference = crate::analysis::rmsf(&frames).unwrap();
        for (actual, expected) in accumulator.values().iter().zip(reference) {
            assert!((actual - expected).abs() < 1e-9, "{actual} vs {expected}");
        }
        assert_eq!(accumulator.count, frames.len());
        assert_eq!(accumulator.mean.len(), 2);
        assert_eq!(accumulator.squared_deviation.len(), 2);
    }

    #[test]
    fn streamed_blocks_match_batch_means_with_skipped_blocks() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::with_position("C", [0.0, 0.0, 0.0].into())));
        system.add_molecule(Molecule::new(Particle::with_position("C", [1.0, 0.0, 0.0].into())));
        let plan = AnalysisPlan {
            timestep_fs: 1.0,
            block_fs: 2.0,
            selections: vec![],
            observables: vec![Observable {
                name: "distance".into(),
                kind: ObservableKind::Distance {
                    first: 0,
                    second: 1,
                },
            }],
        };
        let times = [0.5, 1.0, 2.0, 2.5, 6.0];
        let distances = [1.0, 2.0, 3.0, 5.0, 9.0];
        let rows: Vec<_> = distances.iter().map(|&value| vec![value]).collect();
        let expected = crate::analysis::means(&times, &rows, 2.0).unwrap();
        let file = tempfile::NamedTempFile::new().unwrap();
        {
            let mut output = AnalysisOutput::new(file.path(), plan).unwrap();
            output.setup(&system);
            for (step, (&time, &distance)) in times.iter().zip(&distances).enumerate() {
                system.step = step as u64;
                system.particles_mut().position[1] = [distance, 0.0, 0.0].into();
                output.write_with_time(&system, Some(time));
            }
            assert_eq!(output.blocks.len(), expected.len());
            output.finish(&system);
        }
        let report = std::fs::read_to_string(file.path()).unwrap();
        for (index, block) in expected.iter().enumerate() {
            let line = format!(
                "{index} {:.8} {:.8} {} {:.8}",
                block.start_fs / 1000.0,
                block.end_fs / 1000.0,
                block.samples,
                block.means[0]
            );
            assert!(report.lines().any(|actual| actual == line), "{line}\n{report}");
        }
    }

    #[test]
    fn analysis_uses_supplied_physical_times_instead_of_nominal_timestep() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::with_position("C", [0.0, 0.0, 0.0].into())));
        system.add_molecule(Molecule::new(Particle::with_position("C", [2.0, 0.0, 0.0].into())));
        let plan = AnalysisPlan {
            timestep_fs: 2.0,
            block_fs: 4.0,
            selections: vec![],
            observables: vec![Observable {
                name: "pair".into(),
                kind: ObservableKind::Distance {
                    first: 0,
                    second: 1,
                },
            }],
        };
        let file = tempfile::NamedTempFile::new().unwrap();
        {
            let mut output = AnalysisOutput::new(file.path(), plan).unwrap();
            output.setup(&system);
            assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(
                || output.write(&system)
            ))
            .is_err());
            system.step = 1;
            output.write_with_time(&system, Some(1.5));
            system.step = 2;
            output.write_with_time(&system, Some(2.0));
            assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(
                || output.write_with_time(&system, None)
            ))
            .is_err());
            output.finish(&system);
        }
        let report = std::fs::read_to_string(file.path()).unwrap();
        assert!(report.contains("1 0.00150000 2.00000000"), "{report}");
        assert!(report.contains("2 0.00200000 2.00000000"), "{report}");
    }

    #[test]
    fn nonfinite_frame_does_not_produce_a_finalized_report() {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::with_position("C", [0.0, 0.0, 0.0].into())));
        system.add_molecule(Molecule::new(Particle::with_position("C", [2.0, 0.0, 0.0].into())));
        let plan = AnalysisPlan {
            timestep_fs: 1.0,
            block_fs: 2.0,
            selections: vec![],
            observables: vec![Observable {
                name: "pair".into(),
                kind: ObservableKind::Distance {
                    first: 0,
                    second: 1,
                },
            }],
        };
        let file = tempfile::NamedTempFile::new().unwrap();
        {
            let mut output = AnalysisOutput::new(file.path(), plan).unwrap();
            output.write_with_time(&system, Some(0.0));
            system.particles_mut().position[1][0] = f64::NAN;
            let failed = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                output.write_with_time(&system, Some(1.0));
            }));
            assert!(failed.is_err());
        }
        let report = std::fs::read_to_string(file.path()).unwrap();
        assert!(report.contains("0 0.00000000 2.00000000"), "{report}");
        assert!(!report.contains("# gumol analysis end"), "{report}");
    }

    #[test]
    fn hbond_occupancy_reports_samples_and_block_fractions() {
        let mut system = System::new();
        let mut molecule = Molecule::new(Particle::with_position("O", [0.0, 0.0, 0.0].into()));
        molecule.add_particle_bonded_to(0, Particle::with_position("H", [1.0, 0.0, 0.0].into()));
        system.add_molecule(molecule);
        system.add_molecule(Molecule::new(Particle::with_position("O", [3.0, 0.0, 0.0].into())));
        let plan = AnalysisPlan {
            timestep_fs: 1.0,
            block_fs: 2.0,
            selections: vec![],
            observables: vec![Observable {
                name: "target".into(),
                kind: ObservableKind::HbondOccupancy {
                    donor: 0,
                    hydrogen: 1,
                    acceptor: 2,
                },
            }],
        };
        let file = tempfile::NamedTempFile::new().unwrap();
        {
            let mut output = AnalysisOutput::new(file.path(), plan.clone()).unwrap();
            output.setup(&system);
            system.set_simulation_time_fs(Some(0.0));
            output.write(&system);
            system.step = 1;
            system.set_simulation_time_fs(Some(1.0));
            system.particles_mut().position[2] = [4.0, 0.0, 0.0].into();
            output.write(&system);
            system.step = 2;
            system.set_simulation_time_fs(Some(2.0));
            system.particles_mut().position[2] = [3.0, 0.0, 0.0].into();
            output.write(&system);
            output.finish(&system);
        }
        let report = std::fs::read_to_string(file.path()).unwrap();
        assert!(report.contains("# hbond_occupancy target 0 1 2 2 3 0.66666667"), "{report}");
        assert!(report.contains("0 0.00000000 0.00200000 2 0.50000000"), "{report}");
        assert!(report.contains("1 0.00200000 0.00400000 1 1.00000000"), "{report}");

        let empty = tempfile::NamedTempFile::new().unwrap();
        {
            let mut output = AnalysisOutput::new(empty.path(), plan).unwrap();
            output.setup(&system);
            output.finish(&system);
        }
        let report = std::fs::read_to_string(empty.path()).unwrap();
        assert!(report.contains("# hbond_occupancy target 0 1 2 0 0 NA"), "{report}");
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn flush_failure_is_reported_even_without_scalar_observables() {
        let plan = AnalysisPlan {
            timestep_fs: 2.0,
            block_fs: 4.0,
            selections: vec![SelectionQuery {
                name: "all".into(),
                all: true,
                indices: Vec::new(),
                atoms: Vec::new(),
                particle_names: Vec::new(),
                residues: Vec::new(),
                residue_numbers: Vec::new(),
                elements: Vec::new(),
            }],
            observables: vec![Observable {
                name: "rmsf".into(),
                kind: ObservableKind::Rmsf {
                    selection: "all".into(),
                },
            }],
        };
        let mut output = AnalysisOutput::new("/dev/full", plan).unwrap();
        let mut system = System::new();
        for point in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]] {
            system.add_molecule(Molecule::new(Particle::with_position("C", point.into())));
        }
        output.setup(&system);
        system.set_simulation_time_fs(Some(0.0));
        output.write(&system);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            output.finish(&system);
        }));
        let message = result.expect_err("flush to /dev/full must fail");
        let message = message.downcast_ref::<String>().expect("panic message");
        assert!(message.contains("could not flush file"), "{message}");
    }

    #[test]
    fn report_records_the_fit_and_a_zero_rmsd_on_the_first_frame() {
        let mut system = System::new();
        for point in [
            Vector3D::new(0.0, 0.0, 0.0),
            Vector3D::new(1.0, 0.0, 0.0),
            Vector3D::new(0.0, 1.0, 0.0),
            Vector3D::new(0.0, 0.0, 1.0),
        ] {
            let mut particle = Particle::with_position("C", point);
            particle.mass = 12.0;
            system.add_molecule(Molecule::new(particle));
        }
        let plan = AnalysisPlan {
            timestep_fs: 2.0,
            block_fs: 4.0,
            selections: vec![SelectionQuery {
                name: "backbone".into(),
                all: true,
                indices: Vec::new(),
                atoms: Vec::new(),
                particle_names: Vec::new(),
                residues: Vec::new(),
                residue_numbers: Vec::new(),
                elements: Vec::new(),
            }],
            observables: vec![
                Observable {
                    name: "rmsd".into(),
                    kind: ObservableKind::Rmsd {
                        selection: "backbone".into(),
                    },
                },
                Observable {
                    name: "rmsf".into(),
                    kind: ObservableKind::Rmsf {
                        selection: "backbone".into(),
                    },
                },
            ],
        };
        let file = tempfile::NamedTempFile::new().unwrap();
        {
            let mut output = AnalysisOutput::new(file.path(), plan).unwrap();
            output.setup(&system);
            system.set_simulation_time_fs(Some(0.0));
            output.write(&system);
            system.step = 2;
            system.set_simulation_time_fs(Some(4.0));
            output.write(&system);
            output.finish(&system);
        }
        let mut text = String::new();
        let _ = file.reopen().unwrap().read_to_string(&mut text).unwrap();
        assert!(text.contains("Kabsch fit"), "{text}");
        assert!(text.contains("3.5"), "{text}");
        assert!(text.contains("1.4"), "{text}");
        assert!(text.contains("0 0.00000000 0.00000000"), "{text}");
        assert!(text.contains("# rmsf rmsf selection backbone"), "{text}");
        assert!(text.contains("# blocks"), "{text}");
        assert!(text.ends_with("# gumol analysis end\n"), "{text}");
    }
}
