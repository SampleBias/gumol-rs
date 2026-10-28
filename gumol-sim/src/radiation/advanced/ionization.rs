// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license

//! Direct ionization counts on a native PDB topology.
//!
//! This is stochastic bookkeeping on a classical structure. It is not a
//! quantum ionization calculation and it does not edit G-values. Expected
//! counts are λ = E / W on each track segment. The default W is 30 eV.
//! Solvent residues (`HOH`, `WAT`, `SOL`) are excluded from assignment.
//! Their deposited energy still feeds [`WaterRadiolysis::generate_from_track`].
//! Direct and indirect counts are kept in separate columns.
//!
//! Stochastic draws use [`rand::rngs::StdRng`] (ChaCha12 from `rand` 0.8),
//! seeded with [`rand::SeedableRng::seed_from_u64`]. Segment counts use
//! [`rand_distr::Poisson`]. The chosen atom is one weighted sample with
//! replacement, weight = atomic number. The report names this generator
//! `rand::StdRng`.
//!
//! `--deterministic` uses no random numbers. The count is `f64::round`
//! (half away from zero). The atom is the candidate with the largest atomic
//! number; equal weights keep the smaller PDB serial, which is the write
//! order of the native PDB writer. Track straggling then uses seed 0, so
//! repeated events replay the same path and the same assignment.
//!
//! Distances are Euclidean in the PDB frame, not minimum-image distances.
//! The command does not move atoms, delete atoms, or break bonds.

use std::fmt::Write as _;
use std::panic::{catch_unwind, AssertUnwindSafe};

use gumol_core::{System, Vector3D};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rand_distr::{Distribution, Poisson};

use crate::pdb::{write_pdb, ResidueKind, Topology, WriteOptions};
use crate::radiation::radicals::{RadicalSpecies, WaterRadiolysis};
use crate::radiation::track::{RadiationParticle, RadiationTrack, TrackGenerator, TrackSegment};

const FAMILY: &str = "advanced-radiation";
/// Named in the JSON report. `rand` 0.8 implements this as ChaCha12.
pub const RNG_NAME: &str = "rand::StdRng";
/// Named in the JSON report when counts are rounded instead of drawn.
pub const DETERMINISTIC_RNG: &str = "deterministic-round";
const PAD_ANGSTROM: f64 = 1.0;

/// Failure while preparing or running a direct-ionization count.
#[derive(Debug)]
pub enum IonizeFailure {
    /// The structure, flags, or dose file cannot be used.
    Input(String),
    /// The track generator rejected the particle, or a report could not be written.
    Execution(String),
}

impl IonizeFailure {
    /// Process exit code for this failure.
    pub fn exit_code(&self) -> u8 {
        match self {
            IonizeFailure::Input(_) => 3,
            IonizeFailure::Execution(_) => 4,
        }
    }

    /// JSON `phase` for this failure.
    pub fn phase(&self) -> &'static str {
        match self {
            IonizeFailure::Input(_) => "input",
            IonizeFailure::Execution(_) => "execution",
        }
    }
}

impl std::fmt::Display for IonizeFailure {
    fn fmt(&self, fmt: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            IonizeFailure::Input(message) | IonizeFailure::Execution(message) => {
                write!(fmt, "{message}")
            }
        }
    }
}

/// Dose fields copied out of a phase 4 report. This phase does not recompute them.
#[derive(Clone, Debug, PartialEq)]
pub struct DoseCitation {
    /// Gy/day from the dose file. Null when that file left the integral empty.
    pub absorbed_dose_rate_gy_per_day: Option<f64>,
    /// `reference-checked`, `user-table`, or `exploratory`.
    pub assurance: String,
}

/// How an assigned atom is labeled. The view B-factor uses the larger code.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HitClass {
    /// Atom name `N`, `CA`, `C`, or `O`. A partial backbone still uses this label.
    Backbone,
    /// Any other non-solvent atom.
    SideChain,
}

impl HitClass {
    fn as_str(self) -> &'static str {
        match self {
            HitClass::Backbone => "backbone",
            HitClass::SideChain => "side_chain",
        }
    }

    /// View B-factor. Side chain is 2 and backbone is 3, so the larger code wins.
    fn view_code(self) -> u8 {
        match self {
            HitClass::SideChain => 2,
            HitClass::Backbone => 3,
        }
    }
}

/// One assigned direct ionization. Coordinates are the atom position in Å.
#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    /// 1-based index of this ionization in assignment order.
    pub event: u64,
    /// 1-based index of the track that produced it.
    pub track: u64,
    /// Serial the native PDB writer will use for this atom.
    pub atom_serial: i32,
    /// Index of the atom in [`System`].
    pub system_index: usize,
    /// Trimmed PDB atom name.
    pub atom_name: String,
    /// Trimmed residue name.
    pub residue_name: String,
    /// Chain id. A blank chain is one space.
    pub chain: String,
    /// Residue sequence number.
    pub sequence: i32,
    /// Atom x in Å.
    pub x: f64,
    /// Atom y in Å.
    pub y: f64,
    /// Atom z in Å.
    pub z: f64,
    /// Deposited energy of the segment that produced this ionization, in eV.
    pub energy_ev: f64,
    /// Backbone or side chain.
    pub class: HitClass,
}

/// Hit count on one atom. `charge_delta` is the number of direct hits.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChargeDelta {
    /// Index of the atom in [`System`].
    pub system_index: usize,
    /// Serial the native PDB writer will use.
    pub atom_serial: i32,
    /// Number of direct hits. Each hit adds +1 elementary charge when requested.
    pub charge_delta: u64,
}

/// Assigned direct events. Unassigned counts are separate and are not residues.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DirectCounts {
    /// Assigned hits. Equal to `backbone + side_chain`.
    pub ionizations: u64,
    /// Hits whose atom name is `N`, `CA`, `C`, or `O`.
    pub backbone: u64,
    /// Hits on any other non-solvent atom.
    pub side_chain: u64,
    /// Draws that had no protein atom inside the radius.
    pub unassigned: u64,
}

/// Species totals from [`WaterRadiolysis`], labeled as the indirect column.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IndirectYields {
    /// •OH.
    pub hydroxyl: f64,
    /// e⁻_aq remaining after the existing oxygen-scavenging split.
    pub aqueous_electron: f64,
    /// H•.
    pub hydrogen_atom: f64,
    /// H₂O₂.
    pub hydrogen_peroxide: f64,
    /// O₂⁻•.
    pub superoxide: f64,
    /// H₂.
    pub molecular_hydrogen: f64,
}

/// Parameters for one `ionize` invocation.
#[derive(Clone, Debug)]
pub struct IonizeSettings {
    /// `proton`, `alpha`, `electron`, or `gamma`.
    pub particle: String,
    /// Kinetic energy in MeV.
    pub energy_mev: f64,
    /// Seed for [`StdRng`] and for per-event track straggling. Unused when deterministic.
    pub seed: Option<u64>,
    /// Round counts and pick the heaviest atom instead of drawing.
    pub deterministic: bool,
    /// Mean energy per ionization, in eV. Default 30.
    pub w_ev: f64,
    /// Candidate radius in Å. Default 3.
    pub radius_angstrom: f64,
    /// Track direction in the PDB frame. Default is +x.
    pub direction: Option<Vector3D>,
    /// Track entry in Å. Default is the minimum-x face of the protein box.
    pub entry: Option<Vector3D>,
    /// Independent tracks. Default 1.
    pub events: usize,
    /// Call [`WaterRadiolysis`] on the deposited energy.
    pub indirect: bool,
    /// Copied from a phase 4 file. Does not scale the track count by itself.
    pub dose: Option<DoseCitation>,
    /// Parse and echo the request. Do not generate a track.
    pub validate_only: bool,
}

/// Result of a count, or of a validate preview when the count fields are absent.
#[derive(Clone, Debug)]
pub struct IonizeOutcome {
    /// Present after a run. Absent for `--validate`.
    pub direct: Option<DirectCounts>,
    /// Present after a run that did not pass `--no-indirect`. Absent for `--validate`.
    pub indirect: Option<IndirectYields>,
    /// Assigned hits. Empty for `--validate`.
    pub hits: Vec<Hit>,
    /// One row per atom that was hit at least once.
    pub charge_deltas: Vec<ChargeDelta>,
    /// Tracks in the PDB frame, one per event.
    pub tracks: Vec<RadiationTrack>,
    /// `rand::StdRng` or `deterministic-round`.
    pub rng: &'static str,
}

/// Optional `[ionization]` block. It runs once, before the propagator.
#[derive(Clone, Debug)]
pub struct IonizationTomlSettings {
    /// `proton`, `alpha`, `electron`, or `gamma`.
    pub particle: String,
    /// Kinetic energy in MeV.
    pub energy_mev: f64,
    /// Required unless `deterministic` is set.
    pub seed: Option<u64>,
    /// Round counts instead of drawing them.
    pub deterministic: bool,
    /// Mean energy per ionization, in eV.
    pub w_ev: f64,
    /// Candidate radius in Å.
    pub radius_angstrom: f64,
    /// Track direction.
    pub direction: Option<Vector3D>,
    /// Track entry in Å.
    pub entry: Option<Vector3D>,
    /// Independent tracks.
    pub events: usize,
    /// When false, the indirect column is null and radiolysis is not called.
    pub indirect: bool,
    /// Add +1 charge per hit on the running system.
    pub apply_charges: bool,
    /// `.ionization.json` path.
    pub report: Option<std::path::PathBuf>,
    /// View PDB path.
    pub view: Option<std::path::PathBuf>,
    /// `.track.json` path.
    pub track: Option<std::path::PathBuf>,
    /// Structure PDB with updated charges.
    pub charged_pdb: Option<std::path::PathBuf>,
    /// Phase 4 citation, already read from the dose file.
    pub dose: Option<DoseCitation>,
}

impl IonizationTomlSettings {
    /// Library settings for this block.
    pub fn to_settings(&self) -> IonizeSettings {
        IonizeSettings {
            particle: self.particle.clone(),
            energy_mev: self.energy_mev,
            seed: self.seed,
            deterministic: self.deterministic,
            w_ev: self.w_ev,
            radius_angstrom: self.radius_angstrom,
            direction: self.direction,
            entry: self.entry,
            events: self.events,
            indirect: self.indirect,
            dose: self.dose.clone(),
            validate_only: false,
        }
    }
}

/// Read `assurance` and `absorbed_dose_rate_gy_per_day` from a phase 4 JSON object.
pub fn read_dose_citation(text: &str) -> Result<DoseCitation, IonizeFailure> {
    let assurance = json_string_field(text, "assurance")
        .map_err(|message| IonizeFailure::Input(format!("dose file: {message}")))?;
    let absorbed_dose_rate_gy_per_day = json_f64_field(text, "absorbed_dose_rate_gy_per_day")
        .map_err(|message| IonizeFailure::Input(format!("dose file: {message}")))?;
    Ok(DoseCitation {
        absorbed_dose_rate_gy_per_day,
        assurance,
    })
}

/// Count direct ionizations, or preview the request when `validate_only` is set.
pub fn ionize(
    system: &System,
    topology: &Topology,
    settings: &IonizeSettings,
) -> Result<IonizeOutcome, IonizeFailure> {
    check_request(settings)?;
    if settings.validate_only {
        return Ok(IonizeOutcome {
            direct: None,
            indirect: None,
            hits: Vec::new(),
            charge_deltas: Vec::new(),
            tracks: Vec::new(),
            rng: rng_name(settings),
        });
    }
    if !settings.energy_mev.is_finite() || settings.energy_mev < 0.0 {
        return Err(IonizeFailure::Execution(format!(
            "non-physical particle energy {} MeV",
            settings.energy_mev
        )));
    }
    let tracks = generate_tracks(system, topology, settings)?;
    let outcome = assign_tracks(system, topology, &tracks, settings)?;
    let (direct_hits, unassigned) =
        outcome.direct.map_or((0, 0), |counts| (counts.ionizations, counts.unassigned));
    log::info!(
        "ionization particle={} events={} direct={} unassigned={} rng={}",
        settings.particle,
        settings.events,
        direct_hits,
        unassigned,
        outcome.rng
    );
    Ok(outcome)
}

/// View PDB: same coordinates and residue columns, occupancy 1, B-factor 0, 2, or 3.
pub fn view_pdb(
    system: &System,
    topology: &Topology,
    hits: &[Hit],
) -> Result<String, IonizeFailure> {
    let mut structure = crate::pdb::Structure {
        system: system.clone(),
        topology: topology.clone(),
    };
    let mut code = vec![0_u8; system.size()];
    for hit in hits {
        let next = hit.class.view_code();
        if next > code[hit.system_index] {
            code[hit.system_index] = next;
        }
    }
    for residue in &mut structure.topology.residues {
        for atom in &mut residue.atoms {
            atom.occupancy = 1.0;
            atom.b_factor = f64::from(code[atom.system_index]);
        }
    }
    write_pdb(&structure, WriteOptions { conect: false })
        .map_err(|err| IonizeFailure::Execution(err.to_string()))
}

/// Add +1 elementary charge per direct hit. Positions, bonds, and masses stay put.
pub fn apply_charge_deltas(system: &mut System, deltas: &[ChargeDelta]) {
    for delta in deltas {
        system.particles_mut().charge[delta.system_index] += delta.charge_delta as f64;
    }
}

/// Structure PDB with +1 elementary charge per direct hit. B-factors are unchanged.
pub fn charged_pdb(
    system: &System,
    topology: &Topology,
    deltas: &[ChargeDelta],
) -> Result<String, IonizeFailure> {
    let mut structure = crate::pdb::Structure {
        system: system.clone(),
        topology: topology.clone(),
    };
    apply_charge_deltas(&mut structure.system, deltas);
    write_pdb(&structure, WriteOptions { conect: false })
        .map_err(|err| IonizeFailure::Execution(err.to_string()))
}

/// Stdout object. The file report adds `hits` and `charge_deltas`.
pub fn stdout_json(
    input: &str,
    settings: &IonizeSettings,
    outcome: &IonizeOutcome,
    elapsed_ms: u128,
) -> String {
    body_json(input, settings, outcome, elapsed_ms, false)
}

/// `.ionization.json`: the stdout object plus `hits` and `charge_deltas`.
pub fn report_json(
    input: &str,
    settings: &IonizeSettings,
    outcome: &IonizeOutcome,
    elapsed_ms: u128,
) -> String {
    body_json(input, settings, outcome, elapsed_ms, true)
}

/// `.track.json` segment midpoints in the PDB frame.
pub fn track_json(outcome: &IonizeOutcome) -> String {
    let mut segments = Vec::new();
    for (index, track) in outcome.tracks.iter().enumerate() {
        let event = index as u64 + 1;
        for segment in &track.segments {
            let point = segment.midpoint();
            segments.push(format!(
                "{{\"event\":{event},\"x\":{},\"y\":{},\"z\":{},\"deposited_ev\":{},\"let_kev_per_um\":{}}}",
                json_f64(point[0]),
                json_f64(point[1]),
                json_f64(point[2]),
                json_f64(segment.deposited_energy_ev),
                json_f64(segment.let_kev_per_um),
            ));
        }
    }
    format!("{{\"segments\":[{}]}}", segments.join(","))
}

/// One JSON object for a failed `ionize` call.
pub fn error_json(phase: &str, input: &str, message: &str, code: u8) -> String {
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"error\",\"phase\":{},\"input\":{},\"message\":{},\"exit_code\":{code}}}",
        json_string(FAMILY),
        json_string(phase),
        json_string(input),
        json_string(message),
    )
}

fn body_json(
    input: &str,
    settings: &IonizeSettings,
    outcome: &IonizeOutcome,
    elapsed_ms: u128,
    with_records: bool,
) -> String {
    let records = if with_records {
        format!(
            ",\"hits\":{},\"charge_deltas\":{}",
            hits_json(&outcome.hits),
            deltas_json(&outcome.charge_deltas)
        )
    } else {
        String::new()
    };
    format!(
        "{{\"schema_version\":1,\"family\":{},\"status\":\"ok\",\"operation\":\"ionize\",\"input\":{},\"particle\":{},\"energy_mev\":{},\"seed\":{},\"rng\":{},\"w_ev\":{},\"radius_angstrom\":{},\"events\":{},\"direct\":{},\"indirect\":{},\"dose_assurance\":{}{records},\"elapsed_ms\":{elapsed_ms}}}",
        json_string(FAMILY),
        json_string(input),
        json_string(&settings.particle),
        json_f64(settings.energy_mev),
        settings.seed.map_or_else(|| "null".to_string(), |seed| seed.to_string()),
        json_string(outcome.rng),
        json_f64(settings.w_ev),
        json_f64(settings.radius_angstrom),
        settings.events,
        direct_json(outcome.direct),
        indirect_json(outcome.indirect),
        dose_json(settings.dose.as_ref()),
    )
}

fn check_request(settings: &IonizeSettings) -> Result<(), IonizeFailure> {
    let _ = particle(settings)?;
    if !(settings.w_ev.is_finite() && settings.w_ev > 0.0) {
        return Err(IonizeFailure::Input(format!(
            "w must be a positive finite energy in eV, got {}",
            settings.w_ev
        )));
    }
    if !(settings.radius_angstrom.is_finite() && settings.radius_angstrom >= 0.0) {
        return Err(IonizeFailure::Input(format!(
            "radius must be a finite non-negative length in Å, got {}",
            settings.radius_angstrom
        )));
    }
    if settings.events == 0 {
        return Err(IonizeFailure::Input("events must be at least 1".to_string()));
    }
    let direction = settings.direction.unwrap_or_else(|| Vector3D::new(1.0, 0.0, 0.0));
    if !direction_ok(direction) {
        return Err(IonizeFailure::Input("direction must be a finite non-zero vector".to_string()));
    }
    if !settings.deterministic && settings.seed.is_none() {
        return Err(IonizeFailure::Input(
            "seed is required unless deterministic is set".to_string(),
        ));
    }
    Ok(())
}

fn particle(settings: &IonizeSettings) -> Result<RadiationParticle, IonizeFailure> {
    let energy_mev = settings.energy_mev;
    match settings.particle.as_str() {
        "proton" => Ok(RadiationParticle::Proton { energy_mev }),
        "alpha" => Ok(RadiationParticle::Alpha { energy_mev }),
        "electron" => Ok(RadiationParticle::Electron { energy_mev }),
        "gamma" => Ok(RadiationParticle::Gamma { energy_mev }),
        _ => Err(IonizeFailure::Input(
            "particle must be proton, alpha, electron, or gamma".to_string(),
        )),
    }
}

fn rng_name(settings: &IonizeSettings) -> &'static str {
    if settings.deterministic {
        DETERMINISTIC_RNG
    } else {
        RNG_NAME
    }
}

fn generate_tracks(
    system: &System,
    topology: &Topology,
    settings: &IonizeSettings,
) -> Result<Vec<RadiationTrack>, IonizeFailure> {
    let particle = particle(settings)?;
    let frame = track_frame(system, topology, settings)?;
    let mut tracks = Vec::with_capacity(settings.events);
    for event in 0..settings.events {
        let mut generator = TrackGenerator::new(frame.cell_length);
        let straggling_seed = if settings.deterministic {
            0
        } else {
            settings.seed.expect("seed checked").wrapping_add(event as u64)
        };
        generator.set_straggling_seed(straggling_seed);
        let generated = catch_unwind(AssertUnwindSafe(|| {
            generator.generate(particle, frame.entry_local, frame.direction)
        }));
        let track = generated.map_err(|_| {
            IonizeFailure::Execution("TrackGenerator rejected this particle or entry".to_string())
        })?;
        tracks.push(shift_track(track, frame.shift));
    }
    Ok(tracks)
}

struct Frame {
    shift: Vector3D,
    cell_length: f64,
    entry_local: Vector3D,
    direction: Vector3D,
}

/// Cube that contains the protein (or every atom, when the file is solvent only).
/// The default ray starts on the minimum-x face and travels along +x through the center.
fn track_frame(
    system: &System,
    topology: &Topology,
    settings: &IonizeSettings,
) -> Result<Frame, IonizeFailure> {
    let atoms = located_atoms(system, topology);
    if atoms.is_empty() {
        return Err(IonizeFailure::Input("structure has no atoms".to_string()));
    }
    let protein: Vec<_> = atoms.iter().filter(|atom| !atom.solvent).collect();
    let bounds = if protein.is_empty() {
        atoms.iter().collect()
    } else {
        protein
    };
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for atom in &bounds {
        for axis in 0..3 {
            min[axis] = min[axis].min(atom.position[axis]);
            max[axis] = max[axis].max(atom.position[axis]);
        }
    }
    let entry_world = settings
        .entry
        .unwrap_or_else(|| Vector3D::new(min[0], 0.5 * (min[1] + max[1]), 0.5 * (min[2] + max[2])));
    if !entry_world.iter_components().into_iter().all(|value| value.is_finite()) {
        return Err(IonizeFailure::Input("entry must be a finite point in Å".to_string()));
    }
    for axis in 0..3 {
        min[axis] = min[axis].min(entry_world[axis]) - PAD_ANGSTROM;
        max[axis] = max[axis].max(entry_world[axis]) + PAD_ANGSTROM;
    }
    let shift = Vector3D::new(min[0], min[1], min[2]);
    let entry_local = entry_world - shift;
    let cell_length = (0..3).map(|axis| max[axis] - min[axis]).fold(0.0_f64, f64::max);
    let direction = settings.direction.unwrap_or_else(|| Vector3D::new(1.0, 0.0, 0.0));
    if cell_length <= 0.0 || !inside_cell(cell_length, entry_local) {
        return Err(IonizeFailure::Input("entry does not sit inside the track cell".to_string()));
    }
    Ok(Frame {
        shift,
        cell_length,
        entry_local,
        direction,
    })
}

fn inside_cell(cell_length: f64, position: Vector3D) -> bool {
    (0..3).all(|axis| position[axis] >= 0.0 && position[axis] <= cell_length)
}

fn shift_track(track: RadiationTrack, shift: Vector3D) -> RadiationTrack {
    let segments = track
        .segments
        .into_iter()
        .map(|segment| TrackSegment {
            start: segment.start + shift,
            end: segment.end + shift,
            deposited_energy_ev: segment.deposited_energy_ev,
            let_kev_per_um: segment.let_kev_per_um,
        })
        .collect();
    RadiationTrack {
        particle: track.particle,
        segments,
        total_deposited_ev: track.total_deposited_ev,
        total_path_length: track.total_path_length,
    }
}

fn assign_tracks(
    system: &System,
    topology: &Topology,
    tracks: &[RadiationTrack],
    settings: &IonizeSettings,
) -> Result<IonizeOutcome, IonizeFailure> {
    let atoms = located_atoms(system, topology);
    let mut rng = if settings.deterministic {
        None
    } else {
        Some(StdRng::seed_from_u64(settings.seed.expect("seed checked")))
    };
    let mut hits = Vec::new();
    let mut unassigned = 0_u64;
    let mut backbone = 0_u64;
    let mut side_chain = 0_u64;
    let mut next_event = 1_u64;
    let radius2 = settings.radius_angstrom * settings.radius_angstrom;
    for (track_index, track) in tracks.iter().enumerate() {
        let track_number = track_index as u64 + 1;
        for segment in &track.segments {
            let energy = if segment.deposited_energy_ev.is_finite() {
                segment.deposited_energy_ev.max(0.0)
            } else {
                0.0
            };
            let lambda = energy / settings.w_ev;
            let count = if settings.deterministic {
                rounded_count(lambda)?
            } else {
                poisson_count(rng.as_mut().expect("rng"), lambda)?
            };
            if count == 0 {
                continue;
            }
            let midpoint = segment.midpoint();
            let candidates: Vec<&LocatedAtom> = atoms
                .iter()
                .filter(|atom| !atom.solvent)
                .filter(|atom| (atom.position - midpoint).norm2() <= radius2)
                .collect();
            let weight: u32 = candidates.iter().map(|atom| atom.atomic_number).sum();
            if candidates.is_empty() || weight == 0 {
                unassigned += count;
                continue;
            }
            for _ in 0..count {
                let chosen = if settings.deterministic {
                    deterministic_winner(&candidates)
                } else {
                    weighted_winner(rng.as_mut().expect("rng"), &candidates, weight)
                };
                match chosen.class {
                    HitClass::Backbone => backbone += 1,
                    HitClass::SideChain => side_chain += 1,
                }
                hits.push(Hit {
                    event: next_event,
                    track: track_number,
                    atom_serial: chosen.serial,
                    system_index: chosen.system_index,
                    atom_name: chosen.name.clone(),
                    residue_name: chosen.residue_name.clone(),
                    chain: chosen.chain.clone(),
                    sequence: chosen.sequence,
                    x: chosen.position[0],
                    y: chosen.position[1],
                    z: chosen.position[2],
                    energy_ev: energy,
                    class: chosen.class,
                });
                next_event += 1;
            }
        }
    }
    let indirect = if settings.indirect {
        Some(indirect_yields(tracks))
    } else {
        None
    };
    Ok(IonizeOutcome {
        direct: Some(DirectCounts {
            ionizations: backbone + side_chain,
            backbone,
            side_chain,
            unassigned,
        }),
        indirect,
        charge_deltas: charge_deltas(&hits),
        hits,
        tracks: tracks.to_vec(),
        rng: rng_name(settings),
    })
}

fn indirect_yields(tracks: &[RadiationTrack]) -> IndirectYields {
    let radiolysis = WaterRadiolysis::new();
    let mut yields = IndirectYields {
        hydroxyl: 0.0,
        aqueous_electron: 0.0,
        hydrogen_atom: 0.0,
        hydrogen_peroxide: 0.0,
        superoxide: 0.0,
        molecular_hydrogen: 0.0,
    };
    for track in tracks {
        let inventory = radiolysis.generate_from_track(track);
        yields.hydroxyl += inventory.total_count(RadicalSpecies::Hydroxyl);
        yields.aqueous_electron += inventory.total_count(RadicalSpecies::HydratedElectron);
        yields.hydrogen_atom += inventory.total_count(RadicalSpecies::HydrogenAtom);
        yields.hydrogen_peroxide += inventory.total_count(RadicalSpecies::HydrogenPeroxide);
        yields.superoxide += inventory.total_count(RadicalSpecies::Superoxide);
        yields.molecular_hydrogen += inventory.total_count(RadicalSpecies::MolecularHydrogen);
    }
    yields
}

fn rounded_count(lambda: f64) -> Result<u64, IonizeFailure> {
    if !lambda.is_finite() || lambda < 0.0 {
        return Err(IonizeFailure::Execution(format!(
            "cannot round an ionization count from {lambda}"
        )));
    }
    let rounded = lambda.round();
    if rounded > u64::MAX as f64 {
        return Err(IonizeFailure::Execution("ionization count overflow".to_string()));
    }
    Ok(rounded as u64)
}

fn poisson_count(rng: &mut StdRng, lambda: f64) -> Result<u64, IonizeFailure> {
    if lambda == 0.0 {
        return Ok(0);
    }
    if !lambda.is_finite() || lambda < 0.0 {
        return Err(IonizeFailure::Execution(format!("cannot draw a Poisson count from {lambda}")));
    }
    let distribution = Poisson::new(lambda).map_err(|err| {
        IonizeFailure::Execution(format!("Poisson draw failed for λ={lambda}: {err}"))
    })?;
    Ok(distribution.sample(rng).round() as u64)
}

fn deterministic_winner<'a>(candidates: &[&'a LocatedAtom]) -> &'a LocatedAtom {
    candidates
        .iter()
        .copied()
        .max_by(|left, right| {
            left.atomic_number
                .cmp(&right.atomic_number)
                .then_with(|| right.serial.cmp(&left.serial))
        })
        .expect("candidates are non-empty")
}

fn weighted_winner<'a>(
    rng: &mut StdRng,
    candidates: &[&'a LocatedAtom],
    weight: u32,
) -> &'a LocatedAtom {
    let mut draw = rng.gen::<f64>() * f64::from(weight);
    for candidate in candidates {
        draw -= f64::from(candidate.atomic_number);
        if draw < 0.0 {
            return candidate;
        }
    }
    candidates[candidates.len() - 1]
}

fn charge_deltas(hits: &[Hit]) -> Vec<ChargeDelta> {
    let mut deltas: Vec<ChargeDelta> = Vec::new();
    for hit in hits {
        if let Some(existing) =
            deltas.iter_mut().find(|delta| delta.system_index == hit.system_index)
        {
            existing.charge_delta += 1;
        } else {
            deltas.push(ChargeDelta {
                system_index: hit.system_index,
                atom_serial: hit.atom_serial,
                charge_delta: 1,
            });
        }
    }
    deltas.sort_by_key(|delta| delta.atom_serial);
    deltas
}

struct LocatedAtom {
    serial: i32,
    system_index: usize,
    name: String,
    residue_name: String,
    chain: String,
    sequence: i32,
    position: Vector3D,
    atomic_number: u32,
    class: HitClass,
    solvent: bool,
}

fn located_atoms(system: &System, topology: &Topology) -> Vec<LocatedAtom> {
    let mut serial = 1_i32;
    let mut atoms = Vec::new();
    for residue in &topology.residues {
        let solvent = residue.kind == ResidueKind::Solvent;
        for atom in &residue.atoms {
            let name = atom.name.trim().to_string();
            atoms.push(LocatedAtom {
                serial,
                system_index: atom.system_index,
                class: hit_class(&name),
                name,
                residue_name: residue.name.trim().to_string(),
                chain: residue.chain.clone(),
                sequence: residue.sequence,
                position: system.particles().position[atom.system_index],
                atomic_number: atomic_number(&atom.element),
                solvent,
            });
            serial += 1;
        }
    }
    atoms
}

fn hit_class(name: &str) -> HitClass {
    match name.trim() {
        "N" | "CA" | "C" | "O" => HitClass::Backbone,
        _ => HitClass::SideChain,
    }
}

fn atomic_number(element: &str) -> u32 {
    match normalize_element(element).as_str() {
        "H" => 1,
        "He" => 2,
        "Li" => 3,
        "Be" => 4,
        "B" => 5,
        "C" => 6,
        "N" => 7,
        "O" => 8,
        "F" => 9,
        "Ne" => 10,
        "Na" => 11,
        "Mg" => 12,
        "Al" => 13,
        "Si" => 14,
        "P" => 15,
        "S" => 16,
        "Cl" => 17,
        "Ar" => 18,
        "K" => 19,
        "Ca" => 20,
        "Fe" => 26,
        "Zn" => 30,
        "Se" => 34,
        "Br" => 35,
        "I" => 53,
        _ => 0,
    }
}

fn normalize_element(element: &str) -> String {
    let mut chars = element.trim().chars();
    let Some(first) = chars.next() else {
        return String::new();
    };
    let mut normalized = first.to_ascii_uppercase().to_string();
    if let Some(second) = chars.next() {
        if second.is_ascii_alphabetic() {
            normalized.push(second.to_ascii_lowercase());
        }
    }
    normalized
}

fn direction_ok(direction: Vector3D) -> bool {
    direction.iter_components().into_iter().all(|value| value.is_finite())
        && direction.norm2() > 1.0e-30
}

trait VectorComponents {
    fn iter_components(&self) -> [f64; 3];
}

impl VectorComponents for Vector3D {
    fn iter_components(&self) -> [f64; 3] {
        [self[0], self[1], self[2]]
    }
}

fn direct_json(direct: Option<DirectCounts>) -> String {
    let Some(direct) = direct else {
        return "null".to_string();
    };
    format!(
        "{{\"ionizations\":{},\"backbone\":{},\"side_chain\":{},\"unassigned\":{}}}",
        direct.ionizations, direct.backbone, direct.side_chain, direct.unassigned
    )
}

fn indirect_json(indirect: Option<IndirectYields>) -> String {
    let Some(indirect) = indirect else {
        return "null".to_string();
    };
    format!(
        "{{\"hydroxyl\":{},\"aqueous_electron\":{},\"hydrogen_atom\":{},\"hydrogen_peroxide\":{},\"superoxide\":{},\"molecular_hydrogen\":{},\"model\":\"water-radiolysis-g-value\"}}",
        json_f64(indirect.hydroxyl),
        json_f64(indirect.aqueous_electron),
        json_f64(indirect.hydrogen_atom),
        json_f64(indirect.hydrogen_peroxide),
        json_f64(indirect.superoxide),
        json_f64(indirect.molecular_hydrogen),
    )
}

fn dose_json(dose: Option<&DoseCitation>) -> String {
    let Some(dose) = dose else {
        return "null".to_string();
    };
    format!(
        "{{\"absorbed_dose_rate_gy_per_day\":{},\"assurance\":{}}}",
        dose.absorbed_dose_rate_gy_per_day.map_or_else(|| "null".to_string(), json_f64),
        json_string(&dose.assurance),
    )
}

fn hits_json(hits: &[Hit]) -> String {
    let rows = hits
        .iter()
        .map(|hit| {
            format!(
                "{{\"event\":{},\"atom_serial\":{},\"atom_name\":{},\"residue_name\":{},\"chain\":{},\"sequence\":{},\"x\":{},\"y\":{},\"z\":{},\"energy_ev\":{},\"class\":{}}}",
                hit.event,
                hit.atom_serial,
                json_string(&hit.atom_name),
                json_string(&hit.residue_name),
                json_string(&hit.chain),
                hit.sequence,
                json_f64(hit.x),
                json_f64(hit.y),
                json_f64(hit.z),
                json_f64(hit.energy_ev),
                json_string(hit.class.as_str()),
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    format!("[{rows}]")
}

fn deltas_json(deltas: &[ChargeDelta]) -> String {
    let rows = deltas
        .iter()
        .map(|delta| {
            format!(
                "{{\"atom_serial\":{},\"charge_delta\":{}}}",
                delta.atom_serial, delta.charge_delta
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    format!("[{rows}]")
}

fn json_string(value: &str) -> String {
    let mut escaped = String::from("\"");
    for character in value.chars() {
        match character {
            '"' => escaped.push_str("\\\""),
            '\\' => escaped.push_str("\\\\"),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            other if other.is_control() => {
                let _ = write!(escaped, "\\u{:04x}", u32::from(other));
            }
            other => escaped.push(other),
        }
    }
    escaped.push('"');
    escaped
}

fn json_f64(value: f64) -> String {
    if !value.is_finite() {
        return "null".to_string();
    }
    let text = format!("{value}");
    if text.contains(['.', 'e', 'E']) {
        text
    } else {
        format!("{text}.0")
    }
}

fn json_string_field(text: &str, key: &str) -> Result<String, String> {
    let rest = field_after_colon(text, key)?;
    if !rest.starts_with('"') {
        return Err(format!("'{key}' must be a string"));
    }
    let mut out = String::new();
    let mut chars = rest[1..].chars();
    while let Some(character) = chars.next() {
        match character {
            '"' => return Ok(out),
            '\\' => {
                let escaped = chars.next().ok_or_else(|| format!("'{key}' has a broken escape"))?;
                out.push(match escaped {
                    '"' => '"',
                    '\\' => '\\',
                    'n' => '\n',
                    'r' => '\r',
                    't' => '\t',
                    other => other,
                });
            }
            other => out.push(other),
        }
    }
    Err(format!("'{key}' string is not closed"))
}

fn json_f64_field(text: &str, key: &str) -> Result<Option<f64>, String> {
    let rest = field_after_colon(text, key)?;
    if rest.starts_with("null") {
        return Ok(None);
    }
    let end = rest
        .find(|character: char| {
            !(character.is_ascii_digit() || matches!(character, '+' | '-' | '.' | 'e' | 'E'))
        })
        .unwrap_or(rest.len());
    let token = &rest[..end];
    if token.is_empty() {
        return Err(format!("'{key}' is missing a number"));
    }
    let value: f64 = token.parse().map_err(|_| format!("'{key}' is not a number"))?;
    if !value.is_finite() {
        return Err(format!("'{key}' is not finite"));
    }
    Ok(Some(value))
}

fn field_after_colon<'a>(text: &'a str, key: &str) -> Result<&'a str, String> {
    let pattern = format!("\"{key}\"");
    let start = text.find(&pattern).ok_or_else(|| format!("missing '{key}'"))?;
    let rest = text[start + pattern.len()..].trim_start();
    let rest = rest.strip_prefix(':').ok_or_else(|| format!("'{key}' has no value"))?;
    Ok(rest.trim_start())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdb::{read_pdb, ReadOptions};
    use crate::radiation::track::TrackSegment;

    fn atom_line(
        serial: i32,
        name: &str,
        residue: &str,
        sequence: i32,
        x: f64,
        y: f64,
        z: f64,
        element: &str,
    ) -> String {
        format!(
            "ATOM  {serial:5} {name:<4} {residue:<3} A{sequence:4}    {x:8.3}{y:8.3}{z:8.3}  1.00  0.00           {element:>2}\n"
        )
    }

    fn load(text: &str) -> crate::pdb::Structure {
        read_pdb(text, ReadOptions::default()).expect("pdb")
    }

    fn segment_at(position: Vector3D, energy_ev: f64) -> RadiationTrack {
        RadiationTrack {
            particle: RadiationParticle::Proton { energy_mev: 10.0 },
            segments: vec![TrackSegment {
                start: position - Vector3D::new(0.5, 0.0, 0.0),
                end: position + Vector3D::new(0.5, 0.0, 0.0),
                deposited_energy_ev: energy_ev,
                let_kev_per_um: 1.0,
            }],
            total_deposited_ev: energy_ev,
            total_path_length: 1.0,
        }
    }

    fn deterministic(indirect: bool) -> IonizeSettings {
        IonizeSettings {
            particle: "proton".to_string(),
            energy_mev: 10.0,
            seed: None,
            deterministic: true,
            w_ev: 30.0,
            radius_angstrom: 3.0,
            direction: None,
            entry: None,
            events: 1,
            indirect,
            dose: None,
            validate_only: false,
        }
    }

    #[test]
    fn one_atom_on_the_midpoint_with_e_equal_to_w_is_one_backbone_hit() {
        let pdb = atom_line(1, "CA", "GLY", 1, 0.0, 0.0, 0.0, "C");
        let structure = load(&pdb);
        let track = segment_at(Vector3D::new(0.0, 0.0, 0.0), 30.0);
        let outcome =
            assign_tracks(&structure.system, &structure.topology, &[track], &deterministic(true))
                .expect("assign");
        let direct = outcome.direct.expect("counts");
        assert_eq!(direct.ionizations, 1);
        assert_eq!(direct.backbone, 1);
        assert_eq!(direct.side_chain, 0);
        assert_eq!(direct.unassigned, 0);
        assert_eq!(outcome.hits.len(), 1);
        assert_eq!(outcome.hits[0].atom_name, "CA");
        assert_eq!(outcome.hits[0].class, HitClass::Backbone);
        assert_eq!(outcome.hits[0].atom_serial, 1);
        assert!((outcome.hits[0].energy_ev - 30.0).abs() < 1e-12);
    }

    #[test]
    fn a_solvent_box_has_no_direct_hit_and_matches_radiolysis() {
        let pdb =
            "HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\n";
        let structure = load(pdb);
        let track = segment_at(Vector3D::new(0.0, 0.0, 0.0), 30.0);
        let outcome = assign_tracks(
            &structure.system,
            &structure.topology,
            &[track.clone()],
            &deterministic(true),
        )
        .expect("assign");
        let direct = outcome.direct.expect("counts");
        assert_eq!(direct.ionizations, 0);
        assert_eq!(direct.unassigned, 1);
        assert!(outcome.hits.is_empty());
        let expected = WaterRadiolysis::new().generate_from_track(&track);
        let indirect = outcome.indirect.expect("indirect");
        assert!((indirect.hydroxyl - expected.total_count(RadicalSpecies::Hydroxyl)).abs() < 1e-12);
        assert!(
            (indirect.aqueous_electron - expected.total_count(RadicalSpecies::HydratedElectron))
                .abs()
                < 1e-12
        );
        assert!(
            (indirect.hydrogen_atom - expected.total_count(RadicalSpecies::HydrogenAtom)).abs()
                < 1e-12
        );
        assert!(
            (indirect.hydrogen_peroxide - expected.total_count(RadicalSpecies::HydrogenPeroxide))
                .abs()
                < 1e-12
        );
        assert!(
            (indirect.superoxide - expected.total_count(RadicalSpecies::Superoxide)).abs() < 1e-12
        );
        assert!(
            (indirect.molecular_hydrogen - expected.total_count(RadicalSpecies::MolecularHydrogen))
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn no_indirect_does_not_fill_the_column() {
        let pdb = atom_line(1, "CA", "GLY", 1, 0.0, 0.0, 0.0, "C");
        let structure = load(&pdb);
        let track = segment_at(Vector3D::zero(), 30.0);
        let outcome =
            assign_tracks(&structure.system, &structure.topology, &[track], &deterministic(false))
                .expect("assign");
        assert!(outcome.indirect.is_none());
        assert_eq!(outcome.direct.expect("counts").ionizations, 1);
    }

    #[test]
    fn the_heavier_atom_is_chosen_more_often_and_a_tie_keeps_the_lower_serial() {
        let pdb = format!(
            "{}{}",
            atom_line(4, "CB", "UNK", 1, 0.0, 0.0, 0.0, "C"),
            atom_line(9, "HB", "UNK", 1, 0.0, 0.0, 0.0, "H"),
        );
        let structure = load(&pdb);
        let track = segment_at(Vector3D::zero(), 3000.0);
        let mut carbon = 0_u64;
        let mut hydrogen = 0_u64;
        for seed in 0..40 {
            let settings = IonizeSettings {
                seed: Some(seed),
                deterministic: false,
                w_ev: 30.0,
                ..deterministic(false)
            };
            let outcome =
                assign_tracks(&structure.system, &structure.topology, &[track.clone()], &settings)
                    .expect("assign");
            for hit in &outcome.hits {
                match hit.atom_name.as_str() {
                    "CB" => carbon += 1,
                    "HB" => hydrogen += 1,
                    other => panic!("unexpected atom {other}"),
                }
            }
        }
        assert!(carbon > hydrogen * 2, "carbon {carbon} hydrogen {hydrogen}");

        let tied = format!(
            "{}{}",
            atom_line(4, "CB", "UNK", 1, 0.0, 0.0, 0.0, "C"),
            atom_line(9, "CG", "UNK", 1, 0.0, 0.0, 0.0, "C"),
        );
        let tied = load(&tied);
        let outcome = assign_tracks(
            &tied.system,
            &tied.topology,
            &[segment_at(Vector3D::zero(), 30.0)],
            &deterministic(false),
        )
        .expect("tie");
        assert_eq!(outcome.hits.len(), 1);
        // The writer renumbers atoms in file order, so the earlier carbon is serial 1.
        assert_eq!(outcome.hits[0].atom_serial, 1);
        assert_eq!(outcome.hits[0].class, HitClass::SideChain);
    }

    #[test]
    fn a_chain_end_and_a_gap_do_not_require_a_backbone_quartet() {
        let pdb = format!(
            "{}{}",
            atom_line(1, "N", "GLY", 1, 0.0, 0.0, 0.0, "N"),
            atom_line(2, "CA", "ALA", 3, 8.0, 0.0, 0.0, "C"),
        );
        let structure = load(&pdb);
        assert!(!structure.topology.gaps.is_empty(), "sequence 1 then 3 is a gap");
        let outcome = assign_tracks(
            &structure.system,
            &structure.topology,
            &[segment_at(Vector3D::new(8.0, 0.0, 0.0), 30.0)],
            &deterministic(false),
        )
        .expect("assign");
        let direct = outcome.direct.expect("counts");
        assert_eq!(direct.ionizations, 1);
        assert_eq!(direct.backbone, 1);
        assert_eq!(outcome.hits[0].atom_name, "CA");
        assert_eq!(outcome.hits[0].sequence, 3);
        assert_eq!(outcome.hits[0].residue_name, "ALA");
    }

    #[test]
    fn the_same_seed_repeats_the_hit_list() {
        let pdb = format!(
            "{}{}",
            atom_line(1, "C", "UNK", 1, 0.0, 0.0, 0.0, "C"),
            atom_line(2, "N", "UNK", 1, 0.2, 0.0, 0.0, "N"),
        );
        let structure = load(&pdb);
        let track = segment_at(Vector3D::zero(), 90.0);
        let settings = IonizeSettings {
            seed: Some(7),
            deterministic: false,
            ..deterministic(true)
        };
        let first =
            assign_tracks(&structure.system, &structure.topology, &[track.clone()], &settings)
                .expect("first");
        let second = assign_tracks(&structure.system, &structure.topology, &[track], &settings)
            .expect("second");
        assert_eq!(first.hits, second.hits);
        assert_eq!(first.direct, second.direct);
        assert_eq!(first.rng, RNG_NAME);
    }

    #[test]
    fn charges_stack_on_the_input_charge_and_coordinates_stay() {
        let pdb = atom_line(1, "CA", "GLY", 1, 1.25, -2.5, 3.75, "C");
        let mut structure = load(&pdb);
        structure.system.particles_mut().charge[0] = 0.25;
        let before = structure.system.particles().position[0];
        let outcome = assign_tracks(
            &structure.system,
            &structure.topology,
            &[segment_at(Vector3D::new(1.25, -2.5, 3.75), 60.0)],
            &deterministic(false),
        )
        .expect("assign");
        assert_eq!(outcome.charge_deltas[0].charge_delta, 2);
        apply_charge_deltas(&mut structure.system, &outcome.charge_deltas);
        assert!((structure.system.particles().charge[0] - 2.25).abs() < 1e-12);
        assert!((structure.system.particles().position[0] - before).norm() < 1.0e-12);
        structure.system.particles_mut().charge[0] = 0.0;
        let text = charged_pdb(&structure.system, &structure.topology, &outcome.charge_deltas)
            .expect("write");
        let again = read_pdb(&text, ReadOptions::default()).expect("reread");
        assert!((again.system.particles().charge[0] - 2.0).abs() < 1e-12);
        assert!((again.system.particles().position[0] - before).norm() < 1.0e-3);
        assert!(text.contains("2+"));
    }

    #[test]
    fn the_view_file_keeps_residues_and_uses_only_the_damage_codes() {
        let pdb = format!(
            "{}{}",
            atom_line(1, "CA", "GLY", 1, 0.0, 0.0, 0.0, "C"),
            atom_line(2, "CB", "GLY", 1, 1.5, 0.0, 0.0, "C"),
        );
        let mut structure = load(&pdb);
        structure.topology.residues[0].atoms[0].b_factor = 40.0;
        let outcome = assign_tracks(
            &structure.system,
            &structure.topology,
            &[segment_at(Vector3D::zero(), 30.0)],
            &deterministic(false),
        )
        .expect("assign");
        let text = view_pdb(&structure.system, &structure.topology, &outcome.hits).expect("view");
        let view = load(&text);
        assert_eq!(view.summary().residues, structure.summary().residues);
        for residue in &view.topology.residues {
            for atom in &residue.atoms {
                assert!((atom.occupancy - 1.0).abs() < 1e-9);
                let code = atom.b_factor.round() as i32;
                assert!(matches!(code, 0 | 1 | 2 | 3), "b-factor {}", atom.b_factor);
                assert!((atom.b_factor - f64::from(code)).abs() < 1e-9);
            }
        }
        let ca = &view.topology.residues[0].atoms[0];
        assert!((ca.b_factor - 3.0).abs() < 1e-9);
        let cb = &view.topology.residues[0].atoms[1];
        assert!((cb.b_factor - 0.0).abs() < 1e-9);
        assert!(!text.contains("40.00"));
    }

    #[test]
    fn validate_builds_no_counts_and_a_zero_direction_is_rejected() {
        let pdb = atom_line(1, "CA", "GLY", 1, 0.0, 0.0, 0.0, "C");
        let structure = load(&pdb);
        let mut settings = deterministic(true);
        settings.validate_only = true;
        let outcome = ionize(&structure.system, &structure.topology, &settings).expect("preview");
        assert!(outcome.direct.is_none());
        assert!(outcome.indirect.is_none());
        assert!(outcome.hits.is_empty());
        assert!(outcome.tracks.is_empty());
        settings.validate_only = false;
        settings.direction = Some(Vector3D::zero());
        let error =
            ionize(&structure.system, &structure.topology, &settings).expect_err("direction");
        assert_eq!(error.exit_code(), 3);
        settings.direction = None;
        settings.energy_mev = -1.0;
        let error = ionize(&structure.system, &structure.topology, &settings).expect_err("energy");
        assert_eq!(error.exit_code(), 4);
    }

    #[test]
    fn a_dose_file_is_copied_and_not_recomputed() {
        let citation = read_dose_citation(
            r#"{"assurance":"reference-checked","absorbed_dose_rate_gy_per_day":1.5,"absorbed_dose_rate_gy_per_s":0.1}"#,
        )
        .expect("dose");
        assert_eq!(citation.assurance, "reference-checked");
        assert!((citation.absorbed_dose_rate_gy_per_day.unwrap() - 1.5).abs() < 1e-12);
        let missing = read_dose_citation("{}");
        assert!(missing.is_err());
        assert_eq!(missing.err().map(|err| err.exit_code()), Some(3));
    }
}
