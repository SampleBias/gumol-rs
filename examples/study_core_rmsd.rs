// Gumol — BSD license
//! Measure the core RMSD of fixed-cell segments. The study scripts verify model and selection pins.
#[path = "study_core_rmsd/secondary.rs"]
mod secondary;

use chemfiles::{Frame, Property, Trajectory};
use gumol_core::{CellShape, System, UnitCell, Vector3D};
use gumol_input::{read_amber, AmberOptions};
use gumol_sim::analysis::{
    fitted_rmsd, AnalysisError, AnchoredAssembly, AssemblyLink, WholeMolecule,
};
use serde::Deserialize;
use serde_json::{json, Value};
use std::{collections::HashSet, env, fs, path::PathBuf};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const MAX_BOND_ANGSTROM: f64 = 2.5;
const SOD3_MAX_LINK_ANGSTROM: f64 = 12.0;

#[derive(Deserialize)]
struct Segment {
    start: u64,
    end: u64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Sod3Anchors {
    a193_b101: [usize; 2],
    d193_c157: [usize; 2],
}

enum Imaging {
    Single(WholeMolecule),
    Tetramer(AnchoredAssembly),
}

impl Imaging {
    fn coordinates(&self, system: &System) -> std::result::Result<Vec<Vector3D>, AnalysisError> {
        match self {
            Self::Single(policy) => policy.coordinates(system),
            Self::Tetramer(policy) => policy.coordinates(system),
        }
    }
}

impl Sod3Anchors {
    fn prepare(&self, system: &System, indices: &[usize]) -> Result<(AnchoredAssembly, Value)> {
        let mut links = Vec::new();
        let mut used = HashSet::new();
        for pair in [self.a193_b101, self.d193_c157] {
            let mut atoms = [0; 2];
            for (index, amber) in atoms.iter_mut().zip(pair) {
                *index = amber.checked_sub(1).ok_or("expected one-based SOD3 anchor")?;
                if !indices.contains(index) || !used.insert(*index) {
                    return Err("SOD3 anchors must be distinct selected atoms".into());
                }
            }
            links.push(AssemblyLink {
                first_atom: atoms[0],
                second_atom: atoms[1],
                max_distance: SOD3_MAX_LINK_ANGSTROM,
            });
        }
        let members = [links[0].first_atom, links[0].second_atom];
        let ids = members.map(|atom| system.molecule_id(atom));
        let counts = ids.map(|id| indices.iter().filter(|&&i| system.molecule_id(i) == id).count());
        if ids[0] == ids[1]
            || indices.len() != 2624
            || counts != [1312, 1312]
            || system.molecule_id(links[1].first_atom) != ids[0]
            || system.molecule_id(links[1].second_atom) != ids[1]
        {
            return Err("SOD3 selection must cover the two declared dimers equally".into());
        }
        let policy =
            AnchoredAssembly::new(system, members[0], &members, &links, MAX_BOND_ANGSTROM)?;
        let ranges = ids.map(|id| {
            let range = system.molecule(id).indexes();
            [range.start + 1, range.end]
        });
        Ok((
            policy,
            json!({"dimer_amber_ranges_inclusive": ranges, "max_link_angstrom": SOD3_MAX_LINK_ANGSTROM,
            "a193_b101": self.a193_b101, "d193_c157": self.d193_c157}),
        ))
    }
}

fn selection(text: &str, atoms: usize) -> Result<Vec<usize>> {
    let mut seen = HashSet::new();
    let mut indices = Vec::new();
    for token in text.split_whitespace() {
        let amber: usize = token.parse()?;
        if amber == 0 || amber > atoms || !seen.insert(amber) {
            return Err("invalid or repeated Amber index".into());
        }
        indices.push(amber - 1);
    }
    if indices.len() < 3 {
        return Err("fit needs three noncollinear atoms".into());
    }
    Ok(indices)
}

fn check_geometry(points: &[Vector3D], indices: &[usize]) -> Result<()> {
    let origin = points[indices[0]];
    let axis = indices
        .iter()
        .map(|&i| points[i] - origin)
        .max_by(|a, b| a.norm2().total_cmp(&b.norm2()))
        .unwrap();
    let scale = axis.norm2();
    if scale <= 0.0
        || !indices.iter().any(|&i| (axis ^ (points[i] - origin)).norm() > 1e-10 * scale)
    {
        return Err("degenerate backbone fit".into());
    }
    Ok(())
}

fn box_lengths(frame: &Frame) -> Result<[f64; 3]> {
    let matrix = frame.cell().matrix();
    let lengths = frame.cell().lengths();
    for (i, row) in matrix.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            // The TRR writer constructs right angles using cos(pi/2).
            if !x.is_finite()
                || (i == j && x <= 0.)
                || (i != j && x.abs() > 4. * f64::EPSILON * lengths[j])
            {
                return Err("expected an axis-aligned orthorhombic TRR cell".into());
            }
        }
    }
    Ok(lengths)
}

fn run(
    segments: &[PathBuf],
    cadence: u64,
    timestep: u64,
    anchors: Option<Sod3Anchors>,
    sites: Option<secondary::Sites>,
) -> Result<Value> {
    let first = segments.first().ok_or("no segments")?;
    if cadence == 0 || !matches!(timestep, 1 | 2) {
        return Err("unsupported frame schedule".into());
    }
    let mut system = read_amber(
        &fs::read_to_string(first.join("system.prmtop"))?,
        &fs::read_to_string(first.join("system.inpcrd"))?,
        &AmberOptions {
            cutoff: Some(10.),
            ..Default::default()
        },
    )?;
    if system.cell.shape() != CellShape::Orthorhombic {
        return Err("unsupported Amber cell".into());
    }
    let indices = selection(&fs::read_to_string(first.join("selections"))?, system.size())?;
    let mut secondary = sites
        .map(|s| secondary::Secondary::new(s, &system, indices.len()))
        .transpose()?;
    let model_box = system.cell.lengths();
    let mut imaging = None;
    let mut assembly = None;
    let mut first_matrix = None;
    let mut reference = None;
    let mut samples = Vec::new();
    let mut end = 0;
    let mut frame = Frame::new();
    for dir in segments {
        let boundary: Segment = serde_json::from_slice(&fs::read(dir.join("attempt.json"))?)?;
        if boundary.start != end
            || boundary.end <= end
            || boundary.end > i32::MAX as u64
            || !boundary.end.is_multiple_of(cadence)
        {
            return Err("invalid segment boundaries".into());
        }
        let mut trr = Trajectory::open(dir.join("segment.trr"), 'r')?;
        if trr.nsteps() as u64 != (boundary.end - end) / cadence {
            return Err("TRR frame count differs from segment".into());
        }
        while end < boundary.end {
            end += cadence;
            trr.read(&mut frame)?;
            let Some(Property::Double(time)) = frame.get("time") else {
                return Err("missing frame time".into());
            };
            let expected = (end * timestep) as f64 / 1000.;
            if frame.size() != system.size()
                || frame.step() as u64 != end
                || (time != expected && time != f64::from(expected as f32))
                || (time - expected).abs() > 0.01
            {
                return Err("TRR atom count, step or time differs".into());
            }
            let lengths = box_lengths(&frame)?;
            let matrix = frame.cell().matrix();
            if *first_matrix.get_or_insert(matrix) != matrix {
                return Err("cell changed across frames".into());
            }
            if imaging.is_none() {
                // The fixed input box is rounded to the precision of the TRR box in nanometres.
                if lengths
                    .iter()
                    .zip(model_box.iter())
                    .any(|(trr, model)| (trr - model).abs() > model * f64::from(f32::EPSILON))
                {
                    return Err("trajectory and Amber cells differ".into());
                }
                system.cell = UnitCell::ortho(lengths[0], lengths[1], lengths[2]);
                imaging = Some(match &anchors {
                    Some(anchors) => {
                        let (policy, details) = anchors.prepare(&system, &indices)?;
                        assembly = Some(details);
                        Imaging::Tetramer(policy)
                    }
                    None => {
                        Imaging::Single(WholeMolecule::new(&system, &indices, MAX_BOND_ANGSTROM)?)
                    }
                });
            }
            for (dest, source) in system.particles_mut().position.iter_mut().zip(frame.positions())
            {
                if !source.iter().all(|v| v.is_finite()) {
                    return Err("nonfinite frame coordinate".into());
                }
                *dest = Vector3D::from(*source);
            }
            let coords = imaging.as_ref().unwrap().coordinates(&system)?;
            check_geometry(&coords, &indices)?;
            let target = reference.get_or_insert_with(|| coords.clone());
            let rmsd = fitted_rmsd(&coords, target, &indices)?;
            if !rmsd.is_finite() {
                return Err("nonfinite backbone RMSD".into());
            }
            let mut sample = json!({"step":end,"time_ps":time,"rmsd_angstrom":rmsd});
            if let Some(secondary) = &mut secondary {
                sample["secondary"] = secondary.sample(&system, &coords, target, &indices)?;
            }
            samples.push(sample);
        }
    }
    let mut result = json!({"atoms":system.size(),"selected_atoms":indices.len(),"max_bond_angstrom":MAX_BOND_ANGSTROM,"frames":samples});
    if let Some(secondary) = secondary {
        result["secondary"] = secondary.finish(&indices)?;
    }
    if let Some(assembly) = assembly {
        result["assembly"] = assembly;
    }
    Ok(result)
}

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let cadence = args.next().ok_or("expected CADENCE TIMESTEP_FS SEGMENT...")?.parse()?;
    let timestep = args.next().ok_or("missing timestep")?.parse()?;
    let mut args = args.peekable();
    let anchors = if args.next_if(|arg| arg == "--sod3-anchors").is_some() {
        let bytes = fs::read(args.next().ok_or("missing SOD3 anchor file")?)?;
        Some(serde_json::from_slice(&bytes)?)
    } else {
        None
    };
    let sites = if args.next_if(|arg| arg == "--secondary").is_some() {
        Some(serde_json::from_slice(&fs::read(
            args.next().ok_or("missing secondary site file")?,
        )?)?)
    } else {
        None
    };
    let result =
        run(&args.map(PathBuf::from).collect::<Vec<_>>(), cadence, timestep, anchors, sites)?;
    println!("{result}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle};

    #[test]
    fn tetramer_requires_both_oriented_links() {
        let mut system = System::with_cell(UnitCell::cubic(40.));
        for y in [0., 3.] {
            let atom = |i: usize| Particle::with_position("C", [(i % 40) as f64, y, 0.].into());
            let mut molecule = Molecule::new(atom(0));
            for i in 1..1312 {
                molecule.add_particle_bonded_to(i - 1, atom(i));
            }
            system.add_molecule(molecule);
        }
        let indices: Vec<_> = (0..system.size()).collect();
        let mut anchors = Sod3Anchors {
            a193_b101: [1, 1313],
            d193_c157: [2, 1314],
        };
        let (policy, details) = anchors.prepare(&system, &indices).unwrap();
        assert_eq!(details["dimer_amber_ranges_inclusive"], json!([[1, 1312], [1313, 2624]]));
        policy.coordinates(&system).unwrap();
        anchors.d193_c157 = [2, 1328];
        let (policy, _) = anchors.prepare(&system, &indices).unwrap();
        assert!(policy
            .coordinates(&system)
            .unwrap_err()
            .to_string()
            .contains("declared maximum"));
        anchors.d193_c157 = [1314, 2];
        assert!(anchors.prepare(&system, &indices).is_err());
        anchors.d193_c157 = [1, 1314];
        assert!(anchors.prepare(&system, &indices).is_err());
        anchors.d193_c157 = [0, 1314];
        assert!(anchors.prepare(&system, &indices).is_err());
    }

    #[test]
    fn fit_precision_and_degeneracy() {
        let fixed: Vec<_> = [[1., 1., 1.], [-1., -1., 1.], [-1., 1., -1.], [1., -1., -1.]]
            .into_iter()
            .map(Vector3D::from)
            .collect();
        let indices = selection("1\n2\n3\n4\n", 4).unwrap();
        let mobile: Vec<_> =
            fixed.iter().map(|&v| v * 1.000001 + Vector3D::new(1., 2., 3.)).collect();
        check_geometry(&mobile, &indices).unwrap();
        assert!(
            (fitted_rmsd(&mobile, &fixed, &indices).unwrap() - 3_f64.sqrt() * 1e-6).abs() < 1e-12
        );
        assert!(check_geometry(&[Vector3D::zero(); 4], &indices).is_err());
        assert!(selection("1 2 3 2", 4).is_err());
        assert!(selection("1 2 5", 4).is_err());
    }
}
