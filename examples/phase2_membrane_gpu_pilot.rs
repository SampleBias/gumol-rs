// Gumol — BSD license
//! Experimental GPU-required two-segment membrane engineering sample.
#[cfg(all(feature = "pme", feature = "gpu"))]
mod pilot {
    use gumol_core::{units, DegreesOfFreedom, System, UnitCell, Vector3D};
    use gumol_input::{
        read_amber_with_nonbonded_options, AmberCoulomb, AmberNonbondedOptions, AmberOptions,
    };
    use gumol_sim::md::{
        CSVRThermostat, ConstraintPolicy, ExperimentalMolecularMonteCarloBarostat,
        MolecularDynamics, MolecularVolumeCoupling, VelocityVerlet,
    };
    use gumol_sim::output::{ConstraintHistoryOutput, Output};
    use gumol_sim::{
        recovery::ExperimentalNptCheckpoint, Propagator, Simulation, TemperatureStrategy,
    };
    use serde_json::json;
    use sha2::{Digest, Sha256};
    use std::{
        env, fs,
        fs::{File, OpenOptions},
        io::{BufWriter, Write},
        path::{Path, PathBuf},
        sync::Arc,
        time::Instant,
    };

    struct Frames(BufWriter<File>);

    struct DeviceCounters {
        stats: Arc<gumol_gpu::GpuExecutionStats>,
        output: BufWriter<File>,
    }

    impl DeviceCounters {
        fn new(stats: Arc<gumol_gpu::GpuExecutionStats>, path: &Path) -> Self {
            Self {
                stats,
                output: BufWriter::new(
                    OpenOptions::new().write(true).create_new(true).open(path).unwrap(),
                ),
            }
        }
    }

    impl Output for DeviceCounters {
        fn supports_experimental_npt_resume(&self) -> bool {
            true
        }

        fn setup(&mut self, system: &System) {
            self.write(system);
        }

        fn write(&mut self, system: &System) {
            writeln!(
                self.output,
                "{}",
                json!({"step":system.step,
                "pair":self.stats.snapshot(),"coulomb":self.stats.coulomb_snapshot()})
            )
            .unwrap();
            self.output.flush().unwrap();
        }

        fn finish(&mut self, _: &System) {
            self.output.flush().unwrap();
            self.output.get_ref().sync_all().unwrap();
        }
    }

    struct ReplayFrames {
        frames: Frames,
        start: u64,
        end: u64,
    }

    impl Output for ReplayFrames {
        fn supports_experimental_npt_resume(&self) -> bool {
            true
        }

        fn write(&mut self, system: &System) {
            if (self.start..=self.end).contains(&system.step) {
                self.frames.frame(system);
            }
        }

        fn finish(&mut self, system: &System) {
            self.frames.finish(system);
        }
    }

    // Forward the normal MD propagator and record every actual pressure proposal.
    struct RecordedMd {
        inner: MolecularDynamics,
        trials: BufWriter<File>,
        timings: BufWriter<File>,
        checkpoint_at: Option<(u64, PathBuf, String, String)>,
    }
    impl Propagator for RecordedMd {
        fn experimental_npt_resume_pending(&self) -> bool {
            self.inner.experimental_npt_resume_pending()
        }
        fn validate_system(&self, system: &System) -> Result<(), String> {
            self.inner.validate_system(system)
        }
        fn capture_experimental_npt_checkpoint(
            &self,
            system: &System,
            input: &str,
            bundle: &str,
        ) -> Result<ExperimentalNptCheckpoint, String> {
            self.inner.capture_experimental_npt_checkpoint(system, input, bundle)
        }
        fn timestep_fs(&self) -> Option<f64> {
            self.inner.timestep_fs()
        }
        fn temperature_strategy(&self) -> TemperatureStrategy {
            self.inner.temperature_strategy()
        }
        fn degrees_of_freedom(&self, system: &System) -> DegreesOfFreedom {
            self.inner.degrees_of_freedom(system)
        }
        fn prefers_neighbor_list(&self) -> bool {
            self.inner.prefers_neighbor_list()
        }
        fn setup(&mut self, system: &mut System) {
            self.inner.setup(system);
        }
        fn propagate(&mut self, system: &mut System) {
            let start = Instant::now();
            self.inner.propagate(system);
            writeln!(
                self.timings,
                "{}",
                json!({"step":system.step,"seconds":start.elapsed().as_secs_f64()})
            )
            .unwrap();
            self.timings.flush().unwrap();
            let temperature = system.temperature();
            assert!(temperature.is_finite() && temperature > 0.0 && temperature < 1000.0);
            if let Some(trial) = self.inner.molecular_volume_trial() {
                let energy = trial.energy_change.map(|value| units::to(value, "kJ/mol").unwrap());
                writeln!(self.trials, "{}", json!({"step":system.step,"accepted":trial.accepted,
                "acceptance_uniform":trial.acceptance_uniform,"old_volume_nm3":trial.old_volume/1000.0,
                "proposed_volume_nm3":trial.proposed_volume/1000.0,"length_scale":trial.length_scale,
                "energy_change_kj_mol":energy,"cost":trial.cost})).unwrap();
                self.trials.flush().unwrap();
            }
            if self.checkpoint_at.as_ref().is_some_and(|entry| entry.0 == system.step) {
                let (_, path, input, bundle) = self.checkpoint_at.take().unwrap();
                // Simulation advances its clock immediately after propagate returns.
                let mut completed = system.clone();
                let time = completed.simulation_time_fs().expect("missing simulation clock");
                completed.set_simulation_time_fs(Some(time + self.inner.timestep_fs().unwrap()));
                self.inner
                    .capture_experimental_npt_checkpoint(&completed, &input, &bundle)
                    .unwrap()
                    .write_file_new(path)
                    .unwrap();
            }
        }
        fn finish(&mut self, system: &System) {
            self.inner.finish(system);
            self.trials.flush().unwrap();
            self.trials.get_ref().sync_all().unwrap();
            self.timings.flush().unwrap();
            self.timings.get_ref().sync_all().unwrap();
        }
    }
    impl RecordedMd {
        fn new(inner: MolecularDynamics, path: &Path, timing_path: &Path) -> Self {
            Self {
                inner,
                checkpoint_at: None,
                timings: BufWriter::new(
                    OpenOptions::new().write(true).create_new(true).open(timing_path).unwrap(),
                ),
                trials: BufWriter::new(
                    OpenOptions::new().write(true).create_new(true).open(path).unwrap(),
                ),
            }
        }

        fn checkpoint_at(mut self, step: u64, path: PathBuf, input: &str, bundle: &str) -> Self {
            self.checkpoint_at = Some((step, path, input.into(), bundle.into()));
            self
        }
    }
    impl Frames {
        fn new(path: &Path) -> Self {
            Self(BufWriter::new(
                OpenOptions::new().write(true).create_new(true).open(path).unwrap(),
            ))
        }
        fn frame(&mut self, system: &System) {
            let positions: Vec<[f64; 3]> = system
                .particles()
                .position
                .iter()
                .map(|p| std::array::from_fn(|i| p[i] / 10.0))
                .collect();
            let velocities: Vec<[f64; 3]> = system
                .particles()
                .velocity
                .iter()
                .map(|p| std::array::from_fn(|i| p[i] * 100.0))
                .collect();
            let cell = system.cell.lengths();
            writeln!(self.0, "{}", json!({"step":system.step,"time_ps":system.simulation_time_fs().unwrap()/1000.0,
            "temperature_k":system.temperature(),"positions_nm":positions,"velocities_nm_ps":velocities,
            "box_nm":[cell[0]/10.0,cell[1]/10.0,cell[2]/10.0]})).unwrap();
        }
    }
    impl Output for Frames {
        fn supports_experimental_npt_resume(&self) -> bool {
            true
        }
        fn setup(&mut self, system: &System) {
            self.frame(system);
        }
        fn write(&mut self, system: &System) {
            self.frame(system);
        }
        fn finish(&mut self, _: &System) {
            self.0.flush().unwrap();
            self.0.get_ref().sync_all().unwrap();
        }
    }

    fn sha(path: &Path) -> String {
        format!("{:x}", Sha256::digest(fs::read(path).unwrap()))
    }

    #[cfg(all(feature = "pme", feature = "gpu"))]
    fn capture_backend_comparison(system: &System, path: &Path) {
        let mut cpu = system.clone();
        cpu.clear_force_provider();
        let gpu_force = system.forces();
        let cpu_force = cpu.forces();
        let convert = |forces: Vec<Vector3D>| -> Vec<[f64; 3]> {
            forces
                .iter()
                .map(|f| std::array::from_fn(|i| units::to(f[i], "kJ/mol/nm").unwrap()))
                .collect()
        };
        let result = json!({"step":system.step, "gpu_forces_kj_mol_nm":convert(gpu_force),
        "cpu_forces_kj_mol_nm":convert(cpu_force),
        "shared_energy_kj_mol":units::to(cpu.potential_energy(), "kJ/mol").unwrap()});
        let mut file = OpenOptions::new().write(true).create_new(true).open(path).unwrap();
        writeln!(file, "{result}").unwrap();
        file.sync_all().unwrap();
    }

    pub fn run() {
        let overall = Instant::now();
        let args: Vec<_> = env::args().collect();
        assert_eq!(args.len(), 11, "topology coordinates frame frame-step kind output inspector input-digest bundle-digest mode");
        let expected_step: u64 = args[4].parse().unwrap();
        let kind = args[5].as_str();
        assert!(matches!((kind, expected_step), ("popc", 1000) | ("walp", 2010)));
        let out = Path::new(&args[6]);
        let inspector = Path::new(&args[7]);
        let input = &args[8];
        let bundle = &args[9];
        let (segment_steps, cadence) = match args[10].as_str() {
            "smoke" => (4, 2),
            "pilot" => (500, 100),
            _ => panic!("mode must be smoke or pilot"),
        };
        let mut initial = read_amber_with_nonbonded_options(
            &fs::read_to_string(&args[1]).unwrap(),
            &fs::read_to_string(&args[2]).unwrap(),
            &AmberOptions {
                cutoff: Some(10.0),
                coulomb: AmberCoulomb::Pme,
                ewald_accuracy: 1e-9,
                pme_spacing: 0.5,
            },
            &AmberNonbondedOptions {
                pme_order: 6,
                dispersion_correction: true,
                lj_energy_shift: false,
            },
        )
        .unwrap();
        assert_eq!(initial.size(), if kind == "popc" { 32512 } else { 30976 });
        let frame: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
        assert_eq!(frame["kind"], "geometry-frame-not-restart");
        assert_eq!(frame["step"], expected_step);
        let q: Vec<[f64; 3]> = serde_json::from_value(frame["positions_nm"].clone()).unwrap();
        let v: Vec<[f64; 3]> = serde_json::from_value(frame["velocities_nm_ps"].clone()).unwrap();
        let cell: [f64; 3] = serde_json::from_value(frame["box_nm"].clone()).unwrap();
        assert_eq!(q.len(), initial.size());
        assert_eq!(v.len(), initial.size());
        assert!(q.iter().chain(&v).flatten().all(|x| x.is_finite()));
        assert!(cell.iter().all(|x| x.is_finite() && *x > 2.0));
        initial.cell = UnitCell::ortho(cell[0] * 10.0, cell[1] * 10.0, cell[2] * 10.0);
        for (i, p) in initial.particles_mut().position.iter_mut().enumerate() {
            *p = Vector3D::new(q[i][0] * 10.0, q[i][1] * 10.0, q[i][2] * 10.0);
        }
        for (i, p) in initial.particles_mut().velocity.iter_mut().enumerate() {
            *p = Vector3D::new(v[i][0] / 100.0, v[i][1] / 100.0, v[i][2] / 100.0);
        }
        initial.enable_neighbor_list();
        let provider = std::sync::Arc::new(
            gumol_gpu::GpuForceProvider::new(
                gumol_gpu::GpuAccelerator::new().expect("GPU required"),
            )
            .with_strict_mode(true),
        );
        let stats = provider.stats();
        initial.set_force_provider(provider);
        let integrator =
            || VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds);
        let barostat = |seed| {
            ExperimentalMolecularMonteCarloBarostat::new(
                303.15,
                units::from(1.0, "bar").unwrap(),
                100.0,
                4,
                MolecularVolumeCoupling::SemiIsotropic,
                seed,
            )
            .unwrap()
        };
        let mut md = MolecularDynamics::from_integrator(Box::new(integrator()));
        let thermostat_seed = if kind == "popc" { 20261202 } else { 20261203 };
        let barostat_seed = if kind == "popc" { 20261111 } else { 20261112 };
        md.set_thermostat(Box::new(CSVRThermostat::with_seed(303.15, 100.0, thermostat_seed)));
        md.set_experimental_molecular_barostat(barostat(barostat_seed)).unwrap();
        let history1 = out.join("history-1.jsonl");
        let history2 = out.join("history-2.jsonl");
        let checkpoint1 = out.join("checkpoint-1.json");
        let checkpoint2 = out.join("checkpoint-2.json");
        let frames1 = out.join("frames-1.jsonl");
        let frames2 = out.join("frames-2.jsonl");
        let trials1 = out.join("trials-1.jsonl");
        let trials2 = out.join("trials-2.jsonl");
        let counters1 = out.join("gpu-counters-1.jsonl");
        let counters2 = out.join("gpu-counters-2.jsonl");
        let counters_replay = out.join("gpu-counters-replay.jsonl");
        let mut system = initial.clone();
        let initialization_seconds = overall.elapsed().as_secs_f64();
        let phase = Instant::now();
        capture_backend_comparison(&system, &out.join("backend-initial.json"));
        let initial_comparison_seconds = phase.elapsed().as_secs_f64();
        let initial_counters = json!({"pair":stats.snapshot(),"coulomb":stats.coulomb_snapshot()});
        let mut first =
            Simulation::new(Box::new(RecordedMd::new(md, &trials1, &out.join("timings-1.jsonl"))));
        first.add_output(Box::new(ConstraintHistoryOutput::new(&history1).unwrap()));
        first.add_output(Box::new(DeviceCounters::new(stats.clone(), &counters1)));
        first.add_output_with_frequency(Box::new(Frames::new(&frames1)), cadence);
        let phase = Instant::now();
        first.run(&mut system, segment_steps);
        let first_segment_seconds = phase.elapsed().as_secs_f64();
        let phase = Instant::now();
        first
            .capture_experimental_npt_checkpoint(&system, input, bundle)
            .unwrap()
            .write_file_new(&checkpoint1)
            .unwrap();
        let first_checkpoint_seconds = phase.elapsed().as_secs_f64();
        let first_counters = json!({"pair":stats.snapshot(),"coulomb":stats.coulomb_snapshot()});
        let phase = Instant::now();
        let saved = ExperimentalNptCheckpoint::read_file(&checkpoint1).unwrap();
        let (md, mut resumed) = MolecularDynamics::from_experimental_npt_checkpoint(
            &saved,
            initial.clone(),
            integrator(),
            CSVRThermostat::with_seed(303.15, 100.0, 99),
            barostat(99),
            input,
            bundle,
        )
        .unwrap();
        let restore_seconds = phase.elapsed().as_secs_f64();
        let replay_steps = segment_steps.min(8);
        let replay_end = (segment_steps + replay_steps) as u64;
        let continuation_checkpoint = out.join("continuation-replay-checkpoint.json");
        let replay_checkpoint = out.join("replay-checkpoint.json");
        let recorded = RecordedMd::new(md, &trials2, &out.join("timings-2.jsonl")).checkpoint_at(
            replay_end,
            continuation_checkpoint.clone(),
            input,
            bundle,
        );
        let mut second = Simulation::new(Box::new(recorded));
        second.add_output(Box::new(ConstraintHistoryOutput::new(&history2).unwrap()));
        second.add_output(Box::new(DeviceCounters::new(stats.clone(), &counters2)));
        second.add_output_with_frequency(Box::new(Frames::new(&frames2)), cadence);
        second.add_output(Box::new(ReplayFrames {
            frames: Frames::new(&out.join("continuation-replay-states.jsonl")),
            start: segment_steps as u64 + 1,
            end: (segment_steps + replay_steps) as u64,
        }));
        let phase = Instant::now();
        second.run(&mut resumed, segment_steps);
        let second_segment_seconds = phase.elapsed().as_secs_f64();
        let phase = Instant::now();
        second
            .capture_experimental_npt_checkpoint(&resumed, input, bundle)
            .unwrap()
            .write_file_new(&checkpoint2)
            .unwrap();
        let second_checkpoint_seconds = phase.elapsed().as_secs_f64();
        let final_counters = json!({"pair":stats.snapshot(),"coulomb":stats.coulomb_snapshot()});
        let phase = Instant::now();
        capture_backend_comparison(&resumed, &out.join("backend-final.json"));
        let final_comparison_seconds = phase.elapsed().as_secs_f64();
        let before_replay_counters =
            json!({"pair":stats.snapshot(),"coulomb":stats.coulomb_snapshot()});
        let phase = Instant::now();
        let (md, mut replay_system) = MolecularDynamics::from_experimental_npt_checkpoint(
            &saved,
            initial,
            integrator(),
            CSVRThermostat::with_seed(303.15, 100.0, 99),
            barostat(99),
            input,
            bundle,
        )
        .unwrap();
        let mut replay = Simulation::new(Box::new(RecordedMd::new(
            md,
            &out.join("replay-trials.jsonl"),
            &out.join("replay-timings.jsonl"),
        )));
        replay.add_output(Box::new(ReplayFrames {
            frames: Frames::new(&out.join("replay-states.jsonl")),
            start: segment_steps as u64 + 1,
            end: (segment_steps + replay_steps) as u64,
        }));
        replay.add_output(Box::new(
            ConstraintHistoryOutput::new(out.join("replay-history.jsonl")).unwrap(),
        ));
        replay.add_output(Box::new(DeviceCounters::new(stats.clone(), &counters_replay)));
        replay.run(&mut replay_system, replay_steps);
        replay
            .capture_experimental_npt_checkpoint(&replay_system, input, bundle)
            .unwrap()
            .write_file_new(&replay_checkpoint)
            .unwrap();
        let replay_seconds = phase.elapsed().as_secs_f64();
        let replay_counters = json!({"pair":stats.snapshot(),"coulomb":stats.coulomb_snapshot()});
        let split = segment_steps as u64;
        let manifest = json!({"schema_version":1,"input_sha256":input,"input_bundle_sha256":bundle,
        "inspector_sha256":sha(inspector),"timestep_fs":1.0,"frame_interval_steps":cadence,
        "pressure_interval_steps":4,"device_counters_before_first":initial_counters,"device_counters_after_first":first_counters,"device_counters_after_second":final_counters,"device_counters_before_replay":before_replay_counters,"device_counters_after_replay":replay_counters,
        "timing_seconds":{"initialization":initialization_seconds,"initial_backend_comparison":initial_comparison_seconds,
        "first_segment":first_segment_seconds,"first_checkpoint":first_checkpoint_seconds,"restore":restore_seconds,
        "second_segment":second_segment_seconds,"second_checkpoint":second_checkpoint_seconds,
        "final_backend_comparison":final_comparison_seconds,"replay_with_restore":replay_seconds,
        "total_before_manifest":overall.elapsed().as_secs_f64()},"segments":[
        {"start_step":0,"end_step":split,"start_checkpoint_sha256":null,
         "history":{"path":"history-1.jsonl","sha256":sha(&history1)},
         "checkpoint":{"path":"checkpoint-1.json","sha256":sha(&checkpoint1)},
         "frames":{"path":"frames-1.jsonl","sha256":sha(&frames1)},
         "trials":{"path":"trials-1.jsonl","sha256":sha(&trials1)}},
        {"start_step":split,"end_step":2*split,"start_checkpoint_sha256":sha(&checkpoint1),
         "history":{"path":"history-2.jsonl","sha256":sha(&history2)},
         "checkpoint":{"path":"checkpoint-2.json","sha256":sha(&checkpoint2)},
         "frames":{"path":"frames-2.jsonl","sha256":sha(&frames2)},
         "trials":{"path":"trials-2.jsonl","sha256":sha(&trials2)}}],
        "counter_files":[{"path":"gpu-counters-1.jsonl","sha256":sha(&counters1)},
        {"path":"gpu-counters-2.jsonl","sha256":sha(&counters2)},
        {"path":"gpu-counters-replay.jsonl","sha256":sha(&counters_replay)}],
        "continuation_replay_checkpoint":{"path":"continuation-replay-checkpoint.json","sha256":sha(&continuation_checkpoint)},
        "replay_checkpoint":{"path":"replay-checkpoint.json","sha256":sha(&replay_checkpoint)}});
        let mut file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("manifest.json"))
            .unwrap();
        writeln!(file, "{manifest}").unwrap();
        file.sync_all().unwrap();
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        use gumol_core::{Harmonic, Molecule, Particle};

        fn system() -> System {
            let mut system = System::with_cell(UnitCell::cubic(10.0));
            for x in [1.0, 5.0] {
                let mut carbon = Particle::with_position("C", Vector3D::new(x, 1.0, 1.0));
                carbon.mass = 12.0;
                let mut hydrogen = Particle::with_position("H", Vector3D::new(x + 1.0, 1.0, 1.0));
                hydrogen.mass = 1.0;
                hydrogen.velocity = Vector3D::new(0.0, 0.01, 0.0);
                let mut molecule = Molecule::new(carbon);
                molecule.add_particle_bonded_to(0, hydrogen);
                system.add_molecule(molecule);
            }
            system.set_bond_potential(("C", "H"), Box::new(Harmonic { k: 0.0, x0: 1.0 }));
            system
        }

        fn md() -> MolecularDynamics {
            let mut md = MolecularDynamics::from_integrator(Box::new(
                VelocityVerlet::new(1.0).with_constraint_policy(ConstraintPolicy::HydrogenBonds),
            ));
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, 17)));
            md.set_experimental_molecular_barostat(
                ExperimentalMolecularMonteCarloBarostat::new(
                    300.0,
                    1.0,
                    100.0,
                    2,
                    MolecularVolumeCoupling::SemiIsotropic,
                    19,
                )
                .unwrap(),
            )
            .unwrap();
            md
        }

        #[test]
        fn intermediate_checkpoint_matches_a_completed_simulation_step() {
            let directory = tempfile::tempdir().unwrap();
            let input = "a".repeat(64);
            let bundle = "b".repeat(64);
            let checkpoint = directory.path().join("at-two.json");
            let recorded = RecordedMd::new(
                md(),
                &directory.path().join("trials.jsonl"),
                &directory.path().join("timings.jsonl"),
            )
            .checkpoint_at(2, checkpoint.clone(), &input, &bundle);
            let mut running = system();
            let counters = directory.path().join("gpu-counters.jsonl");
            let stats = Arc::new(gumol_gpu::GpuExecutionStats::default());
            let mut simulation = Simulation::new(Box::new(recorded));
            simulation.add_output(Box::new(DeviceCounters::new(stats, &counters)));
            simulation.run(&mut running, 4);
            let text = fs::read_to_string(counters).unwrap();
            let rows: Vec<serde_json::Value> =
                text.lines().map(|line| serde_json::from_str(line).unwrap()).collect();
            assert_eq!(rows.len(), 5);
            for (step, row) in rows.iter().enumerate() {
                assert_eq!(row["step"], step);
                assert_eq!(row["pair"], json!([0, 0, 0]));
                assert_eq!(row["coulomb"], json!([0, 0, 0]));
            }

            let mut expected_system = system();
            let mut expected = Simulation::new(Box::new(md()));
            expected.run(&mut expected_system, 2);
            let expected = expected
                .capture_experimental_npt_checkpoint(&expected_system, &input, &bundle)
                .unwrap();
            let actual = ExperimentalNptCheckpoint::read_file(checkpoint).unwrap();
            assert_eq!(actual.to_json().unwrap(), expected.to_json().unwrap());
        }
    }
}

#[cfg(all(feature = "pme", feature = "gpu"))]
fn main() {
    pilot::run();
}

#[cfg(not(all(feature = "pme", feature = "gpu")))]
fn main() {
    panic!("requires pme and gpu");
}
