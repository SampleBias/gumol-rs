// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Write selection-driven analysis during a simulation.
//!
//! The series is written as each frame is analyzed. RMSF and block means are
//! written when the simulation finishes, because both need the whole series.
//! The Kabsch reference is the first frame this output sees.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use log::error;

use super::Output;
use crate::analysis::{
    fluctuation_frame, means, reference_frame, resolve, rmsf, scalars, AnalysisPlan,
    ResolvedAnalysis, ResolvedFluctuation, ResolvedScalar, HBOND_MAX_DISTANCE, HBOND_MIN_ANGLE,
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
    times_fs: Vec<f64>,
    rows: Vec<Vec<f64>>,
    fitted: Vec<Vec<Vec<Vector3D>>>,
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
            times_fs: Vec::new(),
            rows: Vec::new(),
            fitted: Vec::new(),
        })
    }

    fn ensure(&mut self, system: &System) {
        if self.resolved.is_some() {
            return;
        }
        let resolved = resolve(&self.plan, system).unwrap_or_else(|err| {
            panic!("analysis selections do not match this system: {err}");
        });
        self.fitted = vec![Vec::new(); resolved.fluctuations.len()];
        self.resolved = Some(resolved);
        self.write_header();
    }

    fn write_header(&mut self) {
        let Some(resolved) = &self.resolved else {
            return;
        };
        writeln_or_log!(self, "# gumol analysis");
        writeln_or_log!(
            self,
            "# rmsd and rmsf: Kabsch fit of the named atoms to the first analyzed frame"
        );
        writeln_or_log!(
            self,
            "# rmsf: root-mean-square distance of the fitted positions from their mean, angstrom"
        );
        writeln_or_log!(self, "# rg: mass-weighted radius of gyration, angstrom");
        writeln_or_log!(
            self,
            "# hbond: d(D-A) <= {HBOND_MAX_DISTANCE} A and angle D-H-A >= {HBOND_MIN_ANGLE} degrees; both heavy atoms are in the selection"
        );
        writeln_or_log!(
            self,
            "# sasa: Shrake-Rupley, probe {PROBE_RADIUS} A, Bondi organic radii, area of the selection, occlusion by every atom, angstrom^2"
        );
        writeln_or_log!(self, "# distance: minimum-image pair distance, angstrom");
        writeln_or_log!(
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
        writeln_or_log!(self, "{header}");
    }
}

impl Output for AnalysisOutput {
    fn setup(&mut self, system: &System) {
        self.ensure(system);
    }

    fn write(&mut self, system: &System) {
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
            self.fitted[index].push(fitted);
        }
        let time_fs = system.step as f64 * self.plan.timestep_fs;
        self.times_fs.push(time_fs);
        self.rows.push(values.clone());
        let mut line = format!("{} {:.8}", system.step, time_fs / 1000.0);
        for value in &values {
            push_number(&mut line, *value);
        }
        writeln_or_log!(self, "{line}");
    }

    fn finish(&mut self, system: &System) {
        let Some(resolved) = self.resolved.clone() else {
            return;
        };
        let fitted = std::mem::take(&mut self.fitted);
        for (fluctuation, samples) in resolved.fluctuations.iter().zip(fitted) {
            self.write_rmsf(system, fluctuation, &samples);
        }
        if resolved.scalars.is_empty() {
            return;
        }
        let blocks = means(&self.times_fs, &self.rows, self.plan.block_fs).unwrap_or_else(|err| {
            panic!("analysis block means failed: {err}");
        });
        writeln_or_log!(self, "# blocks");
        let mut header = String::from("# block start_ps end_ps samples");
        for column in &resolved.scalars {
            header.push(' ');
            header.push_str(scalar_name(column));
        }
        writeln_or_log!(self, "{header}");
        for (index, block) in blocks.iter().enumerate() {
            let mut line = format!(
                "{index} {:.8} {:.8} {}",
                block.start_fs / 1000.0,
                block.end_fs / 1000.0,
                block.samples
            );
            for value in &block.means {
                push_number(&mut line, *value);
            }
            writeln_or_log!(self, "{line}");
        }
        let _ = self.file.flush();
    }
}

impl AnalysisOutput {
    fn write_rmsf(
        &mut self,
        system: &System,
        fluctuation: &ResolvedFluctuation,
        samples: &[Vec<Vector3D>],
    ) {
        if samples.is_empty() {
            return;
        }
        let values = rmsf(samples).unwrap_or_else(|err| panic!("RMSF failed: {err}"));
        writeln_or_log!(self, "# rmsf {} selection {}", fluctuation.name, fluctuation.selection);
        writeln_or_log!(self, "# index atom residue residue_number rmsf_A");
        for (offset, &index) in fluctuation.indices.iter().enumerate() {
            let (atom, residue, number) = label_of(system, index);
            writeln_or_log!(self, "{index} {atom} {residue} {number} {:.8}", values[offset]);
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
        | ResolvedScalar::Distance { name, .. } => name,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{Observable, ObservableKind, SelectionQuery};
    use gumol_core::{Molecule, Particle, Vector3D};
    use std::io::Read;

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
            output.write(&system);
            system.step = 2;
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
