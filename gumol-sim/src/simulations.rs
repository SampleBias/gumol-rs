// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use log::{info, warn};

use gumol_core::{DegreesOfFreedom, System, Vector3D};

use crate::output::Output;
use crate::propagator::{Propagator, TemperatureStrategy};

/// Writing an output at a given frequency
struct OutputFrequency {
    /// The output to use
    output: Box<dyn Output>,
    /// The frequency. `output` will be used every time the system step matches
    /// this frequency.
    frequency: u64,
}

impl OutputFrequency {
    pub fn new(output: Box<dyn Output>) -> OutputFrequency {
        OutputFrequency {
            frequency: 1,
            output: output,
        }
    }

    pub fn with_frequency(output: Box<dyn Output>, frequency: u64) -> OutputFrequency {
        assert!(frequency > 0, "output frequency must be positive");
        assert!(
            frequency == 1 || !output.requires_every_step(),
            "this output requires frequency = 1"
        );
        OutputFrequency {
            frequency: frequency,
            output: output,
        }
    }
}

impl Output for OutputFrequency {
    fn supports_experimental_npt_resume(&self) -> bool {
        self.output.supports_experimental_npt_resume()
    }
    fn setup(&mut self, system: &System) {
        self.output.setup(system);
    }

    fn write(&mut self, system: &System) {
        if system.step.is_multiple_of(self.frequency) {
            self.output.write(system);
        }
    }

    fn write_with_time(&mut self, system: &System, time_fs: Option<f64>) {
        if system.step.is_multiple_of(self.frequency) {
            self.output.write_with_time(system, time_fs);
        }
    }

    fn finish(&mut self, system: &System) {
        self.output.finish(system);
    }
}

/// The Simulation struct holds all the needed algorithms for running the
/// simulation. It should be use together with a `System` to perform the
/// simulation.
pub struct Simulation {
    propagator: Box<dyn Propagator>,
    outputs: Vec<OutputFrequency>,
    completed_steps: usize,
    physical_time_fs: Option<f64>,
}

impl Simulation {
    /// Create a new Simulation from a Propagator.
    pub fn new(propagator: Box<dyn Propagator>) -> Simulation {
        Simulation {
            propagator: propagator,
            outputs: Vec::new(),
            completed_steps: 0,
            physical_time_fs: None,
        }
    }

    /// Run the simulation on System for `nsteps` steps.
    pub fn run(&mut self, system: &mut System, nsteps: usize) {
        const NEIGHBOR_LIST_AUTO_THRESHOLD: usize = 500;
        if self.propagator.experimental_npt_resume_pending() {
            assert!(nsteps > 0, "a resumed NPT segment must have at least one step");
            assert!(
                self.outputs.iter().all(Output::supports_experimental_npt_resume),
                "resumed NPT segments require fresh, non-overwriting outputs"
            );
        }
        self.propagator.validate_system(system).expect("unsupported simulation system");
        self.completed_steps = 0;
        self.physical_time_fs = self.propagator.timestep_fs().map(|_| 0.0);
        if self.physical_time_fs.is_some()
            && system.step == 0
            && system.simulation_time_fs().is_none()
        {
            system.set_simulation_time_fs(Some(0.0));
        }
        match self.propagator.temperature_strategy() {
            TemperatureStrategy::External(temperature) => {
                system.simulated_temperature(Some(temperature));
            }
            TemperatureStrategy::Velocities => system.simulated_temperature(None),
            TemperatureStrategy::None => {}
        }

        system.simulated_degrees_of_freedom = self.propagator.degrees_of_freedom(system);
        match system.simulated_degrees_of_freedom {
            DegreesOfFreedom::Molecules => info!("All molecules are treated as rigid bodies"),
            DegreesOfFreedom::Particles => {
                info!("All particles are allowed to move in this simulation");
            }
            DegreesOfFreedom::Frozen(n) => info!("{n} degrees of freedom are frozen"),
        }

        system.check();

        // Automatically enable a cell-list based neighbor list for large
        // systems when the propagator benefits from it (e.g. MD). This turns
        // the default O(N²) pair iteration into an O(N) one.
        if self.propagator.prefers_neighbor_list()
            && system.neighbor_list().is_none()
            && system.size() >= NEIGHBOR_LIST_AUTO_THRESHOLD
            && !system.cell.is_infinite()
        {
            info!("Automatically enabling neighbor list for {} particles", system.size());
            system.enable_neighbor_list();
        }

        // Build the neighbor list before the first step if enabled
        system.update_neighbor_list();
        self.setup(system);

        for i in 0..nsteps {
            if self.propagator.is_complete() {
                break;
            }
            system.step += 1;
            self.propagator.propagate(system);
            self.completed_steps += 1;
            if let Some(dt) = self.propagator.timestep_fs() {
                assert!(
                    dt.is_finite() && dt > 0.0,
                    "physical timestep must be finite and positive"
                );
                *self.physical_time_fs.get_or_insert(0.0) += dt;
                if !self.propagator.updates_system_time() {
                    let time = system.simulation_time_fs().map(|value| value + dt);
                    system.set_simulation_time_fs(time);
                }
            } else {
                system.set_simulation_time_fs(None);
            }

            // Propagators that prefer a neighbor list (MD, minimization) update
            // it immediately after moving particles and before evaluating forces.
            // Only fall back to a post-step update for custom propagators that
            // do not manage the neighbor list themselves.
            if !self.propagator.prefers_neighbor_list() {
                system.update_neighbor_list();
            }

            for output in &mut self.outputs {
                output.write_with_time(system, system.simulation_time_fs());
            }

            if i % 10_000 == 0 {
                sanity_check(system);
            }
        }
        self.finish(system);
        sanity_check(system);
    }

    /// Integration steps actually completed in the last run.
    pub fn completed_steps(&self) -> usize {
        self.completed_steps
    }
    /// Capture a supported experimental molecular-NPT checkpoint after a completed run.
    /// Input identity and output continuity remain the caller's responsibility.
    pub fn capture_experimental_npt_checkpoint(
        &self,
        system: &System,
        input: &str,
        bundle: &str,
    ) -> Result<crate::recovery::ExperimentalNptCheckpoint, String> {
        self.propagator.capture_experimental_npt_checkpoint(system, input, bundle)
    }
    /// Physical time advanced during the last run, in fs; None for MC/minimization.
    pub fn physical_time_fs(&self) -> Option<f64> {
        self.physical_time_fs
    }
    /// Capture the CSVR random stream, not the other state needed to resume a run.
    pub fn csvr_random_state(&self) -> Result<crate::md::CSVRRandomState, &'static str> {
        self.propagator.csvr_random_state()
    }
    /// Restore the CSVR stream after independently validating and restoring other state.
    pub fn restore_csvr_random_state(
        &mut self,
        state: &crate::md::CSVRRandomState,
    ) -> Result<(), &'static str> {
        self.propagator.restore_csvr_random_state(state)
    }
    /// Cascade report, including bounded runs.
    pub fn cascade_report(&self) -> Option<&crate::radiation::CascadeReport> {
        self.propagator.cascade_report()
    }

    /// Add a new `Output` algorithm in the outputs list
    pub fn add_output(&mut self, output: Box<dyn Output>) {
        self.outputs.push(OutputFrequency::new(output));
    }

    /// Add a new `Output` algorithm in the outputs list, which will be used
    /// at the given frequency. The output will be used every time the system
    /// step matches this frequency.
    pub fn add_output_with_frequency(&mut self, output: Box<dyn Output>, frequency: u64) {
        self.outputs.push(OutputFrequency::with_frequency(output, frequency));
    }

    fn setup(&mut self, system: &mut System) {
        self.propagator.setup(system);
        for output in &mut self.outputs {
            output.setup(system);
        }
    }

    fn finish(&mut self, system: &mut System) {
        self.propagator.finish(system);
        for output in &mut self.outputs {
            output.finish(system);
        }
    }
}

/// Perform some sanity checks on the system
fn sanity_check(system: &System) {
    assert!(
        system
            .particles()
            .position
            .iter()
            .chain(system.particles().velocity.iter())
            .all(|v| v.iter().all(|x| x.is_finite())),
        "simulation contains non-finite positions or velocities"
    );
    for position in system.particles().position {
        // The value of 1e6 A should be a good enough threshold. Even with
        // big boxes (100 A), and going through the boxes multiple time,
        // the particles positions should stay bellow this point.
        if any(position, |x| x.abs() > 1e6) {
            warn!(
                "Some particles have moved very far from the origin, \
                 the simulation might be exploding"
            );
            // we don't want to spam the output, so we return early if a
            // problem was found
            return;
        }
    }

    for velocity in system.particles().velocity {
        // Velocity threshold is 1000 A / fs
        if any(velocity, |x| x.abs() > 1000.0) {
            warn!(
                "Some particles have a very high velocity, \
                 the simulation might be exploding"
            );
            return;
        }
    }
}

fn any<F: Fn(f64) -> bool>(vector: &Vector3D, function: F) -> bool {
    function(vector[0]) || function(vector[1]) || function(vector[2])
}

#[cfg(test)]
mod time_tests {
    use super::*;
    use gumol_core::{Molecule, Particle};
    use std::cell::RefCell;
    use std::rc::Rc;

    struct VariableSteps {
        n: usize,
        dt: f64,
    }
    impl Propagator for VariableSteps {
        fn temperature_strategy(&self) -> TemperatureStrategy {
            TemperatureStrategy::None
        }
        fn degrees_of_freedom(&self, _: &System) -> DegreesOfFreedom {
            DegreesOfFreedom::Particles
        }
        fn timestep_fs(&self) -> Option<f64> {
            Some(self.dt)
        }
        fn propagate(&mut self, _: &mut System) {
            self.dt = [1.0, 2.0, 0.5, 1.0][self.n % 4];
            self.n += 1;
        }
    }
    struct Recorder(Rc<RefCell<Vec<Option<f64>>>>);
    impl Output for Recorder {
        fn write(&mut self, _: &System) {
            panic!("timed output expected");
        }
        fn write_with_time(&mut self, _: &System, time: Option<f64>) {
            self.0.borrow_mut().push(time);
        }
    }
    fn system() -> System {
        let mut system = System::new();
        system.add_molecule(Molecule::new(Particle::new("Ar")));
        system
    }

    #[test]
    fn simulation_exposes_csvr_stream_for_split_force_free_run() {
        use crate::md::{CSVRRandomState, CSVRThermostat, MolecularDynamics};
        fn simulation(seed: u64) -> Simulation {
            let mut md = MolecularDynamics::new(1.0);
            md.set_thermostat(Box::new(CSVRThermostat::with_seed(300.0, 100.0, seed)));
            Simulation::new(Box::new(md))
        }
        let mut initial = system();
        initial.particles_mut().velocity[0] = [0.01, 0.02, 0.03].into();
        let mut uninterrupted = initial.clone();
        let mut split = initial;
        simulation(17).run(&mut uninterrupted, 30);
        let mut first = simulation(17);
        first.run(&mut split, 10);
        let state =
            CSVRRandomState::from_json(&first.csvr_random_state().unwrap().to_json()).unwrap();
        let mut resumed = simulation(99);
        resumed.restore_csvr_random_state(&state).unwrap();
        resumed.run(&mut split, 20);
        assert_eq!(uninterrupted.step, split.step);
        assert_eq!(uninterrupted.simulation_time_fs(), split.simulation_time_fs());
        assert_eq!(uninterrupted.particles().position, split.particles().position);
        assert_eq!(uninterrupted.particles().velocity, split.particles().velocity);
    }

    #[test]
    fn actual_step_durations_accumulate_across_runs() {
        let records = Rc::new(RefCell::new(Vec::new()));
        let mut simulation = Simulation::new(Box::new(VariableSteps { n: 0, dt: 1.0 }));
        simulation.add_output(Box::new(Recorder(records.clone())));
        let mut system = system();
        simulation.run(&mut system, 3);
        simulation.run(&mut system, 1);
        assert_eq!(*records.borrow(), vec![Some(1.0), Some(3.0), Some(3.5), Some(4.5)]);
        assert_eq!(system.simulation_time_fs(), Some(4.5));
        assert_eq!(simulation.physical_time_fs(), Some(1.0));
    }

    #[test]
    fn unknown_start_time_stays_unknown_until_explicitly_supplied() {
        let records = Rc::new(RefCell::new(Vec::new()));
        let mut simulation = Simulation::new(Box::new(VariableSteps { n: 0, dt: 1.0 }));
        simulation.add_output(Box::new(Recorder(records.clone())));
        let mut system = system();
        system.step = 10;
        simulation.run(&mut system, 1);
        assert_eq!(*records.borrow(), vec![None]);
        system.set_simulation_time_fs(Some(50.0));
        simulation.run(&mut system, 1);
        assert_eq!(*records.borrow(), vec![None, Some(52.0)]);
    }

    #[test]
    fn adaptive_integrator_reports_accumulated_actual_time() {
        use crate::md::{AdaptiveTimestep, Control, MolecularDynamics};
        struct SpeedChange;
        impl Control for SpeedChange {
            fn control(&mut self, system: &mut System) {
                system.particles_mut().velocity[0] = [0.06, 0.0, 0.0].into();
            }
        }
        let mut md =
            MolecularDynamics::from_integrator(Box::new(AdaptiveTimestep::new(2.0, 0.01, 0.03)));
        md.add_control(Box::new(SpeedChange));
        let mut simulation = Simulation::new(Box::new(md));
        let records = Rc::new(RefCell::new(Vec::new()));
        simulation.add_output(Box::new(Recorder(records.clone())));
        let dir = tempfile::tempdir().unwrap();
        let trajectory = dir.path().join("adaptive.gro");
        simulation.add_output(Box::new(crate::output::TrajectoryOutput::new(&trajectory).unwrap()));
        let mut system = system();
        system.particles_mut().velocity[0] = [0.02, 0.0, 0.0].into();
        simulation.run(&mut system, 3);
        let times = records.borrow();
        for (actual, expected) in times.iter().zip([1.5, 2.0, 2.5]) {
            assert!((actual.unwrap() - expected).abs() < 1e-12, "{times:?}");
        }
        drop(simulation);
        let text = std::fs::read_to_string(trajectory).unwrap();
        let titles: Vec<_> = text.lines().filter(|line| line.starts_with("Gumol t=")).collect();
        assert_eq!(
            titles,
            [
                "Gumol t= 0.00150000",
                "Gumol t= 0.00200000",
                "Gumol t= 0.00250000"
            ]
        );
    }
}
