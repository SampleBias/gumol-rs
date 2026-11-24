// Gumol — BSD license
use gumol_core::{System, Vector3D};
use gumol_sim::analysis::{
    fitted_coordinates, hbond_present, periodic_site_area, radius_of_gyration_at,
    validate_hbond_triplet,
};
use serde::Deserialize;
use serde_json::{json, Value};
use std::collections::{BTreeMap, HashSet};

use super::Result;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Sites {
    pub distances: BTreeMap<String, [usize; 2]>,
    pub hbonds: BTreeMap<String, [usize; 3]>,
    pub surfaces: BTreeMap<String, usize>,
}

impl Sites {
    pub fn prepare(&mut self, system: &System) -> Result<()> {
        if self.distances.is_empty() || self.hbonds.is_empty() || self.surfaces.is_empty() {
            return Err("incomplete secondary endpoint selection".into());
        }
        for group in self
            .distances
            .values_mut()
            .map(|a| a.as_mut_slice())
            .chain(self.hbonds.values_mut().map(|a| a.as_mut_slice()))
            .chain(self.surfaces.values_mut().map(std::slice::from_mut))
        {
            let mut seen = HashSet::new();
            for atom in group {
                if *atom == 0 || *atom > system.size() || !seen.insert(*atom) {
                    return Err("invalid or repeated Amber site atom".into());
                }
                *atom -= 1;
            }
        }
        for &[d, h, a] in self.hbonds.values() {
            validate_hbond_triplet(system, d, h, a)?;
        }
        Ok(())
    }
}

pub struct Secondary {
    sites: Sites,
    frames: u64,
    mean: Vec<Vector3D>,
    sum_squares: Vec<f64>,
    counts: BTreeMap<String, u64>,
}

impl Secondary {
    pub fn new(mut sites: Sites, system: &System, selected: usize) -> Result<Self> {
        sites.prepare(system)?;
        let counts = sites.hbonds.keys().map(|k| (k.clone(), 0)).collect();
        Ok(Self {
            sites,
            frames: 0,
            mean: vec![Vector3D::zero(); selected],
            sum_squares: vec![0.; selected],
            counts,
        })
    }

    pub fn sample(
        &mut self,
        system: &System,
        coords: &[Vector3D],
        target: &[Vector3D],
        ids: &[usize],
    ) -> Result<Value> {
        let rg = radius_of_gyration_at(coords, system.particles().mass, ids)?;
        let fitted = fitted_coordinates(coords, target, ids)?;
        self.frames += 1;
        for ((mean, m2), point) in self.mean.iter_mut().zip(&mut self.sum_squares).zip(fitted) {
            let delta = point - *mean;
            *mean += delta / self.frames as f64;
            *m2 += delta * (point - *mean);
        }
        let mut distances = BTreeMap::new();
        for (name, &[i, j]) in &self.sites.distances {
            let distance = system.distance(i, j);
            if !distance.is_finite() {
                return Err("nonfinite secondary distance".into());
            }
            distances.insert(name, distance);
        }
        let mut present = BTreeMap::new();
        for (name, &[d, h, a]) in &self.sites.hbonds {
            let state = hbond_present(system, d, h, a)?;
            *self.counts.get_mut(name).unwrap() += u64::from(state);
            present.insert(name, state);
        }
        let mut areas = BTreeMap::new();
        for (name, &atom) in &self.sites.surfaces {
            areas.insert(name, periodic_site_area(system, atom)?);
        }
        if !rg.is_finite() {
            return Err("nonfinite radius of gyration".into());
        }
        Ok(
            json!({"rg_angstrom":rg,"distances_angstrom":distances,"hbond_present":present,"site_area_angstrom2":areas}),
        )
    }

    pub fn finish(self, indices: &[usize]) -> Result<Value> {
        let mut rmsf = Vec::with_capacity(indices.len());
        for (i, m2) in indices.iter().zip(self.sum_squares) {
            let value = (m2 / self.frames as f64).sqrt();
            if !value.is_finite() {
                return Err("nonfinite fitted fluctuation".into());
            }
            rmsf.push(json!([i + 1, value]));
        }
        let occupancy: BTreeMap<_, _> = self
            .counts
            .into_iter()
            .map(|(k, c)| (k, c as f64 / self.frames as f64))
            .collect();
        Ok(
            json!({"frames":self.frames,"rmsf_amber_index_angstrom":rmsf,"hbond_occupancy":occupancy}),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gumol_core::{Molecule, Particle, UnitCell};

    #[test]
    fn fitted_population_fluctuation_resolves_small_motion() {
        let mut system = System::with_cell(UnitCell::cubic(40.));
        let tetra = [[1., 1., 1.], [-1., -1., 1.], [-1., 1., -1.], [1., -1., -1.]];
        for xyz in tetra {
            system.add_molecule(Molecule::new(Particle::with_position("C", xyz.into())));
        }
        let mut donor = Molecule::new(Particle::with_position("N", [10., 0., 0.].into()));
        donor.add_particle_bonded_to(0, Particle::with_position("H", [11., 0., 0.].into()));
        system.add_molecule(donor);
        system.add_molecule(Molecule::new(Particle::with_position("O", [13.5, 0., 0.].into())));
        let sites = Sites {
            distances: BTreeMap::from([("pair".into(), [5, 7])]),
            hbonds: BTreeMap::from([("triplet".into(), [5, 6, 7])]),
            surfaces: BTreeMap::from([("site".into(), 5)]),
        };
        let ids = [0, 1, 2, 3];
        let fixed = system.particles().position.to_vec();
        let mut moving = fixed.clone();
        for p in &mut moving[..4] {
            *p *= 1.000001;
        }
        let mut acc = Secondary::new(sites, &system, ids.len()).unwrap();
        let f1 = acc.sample(&system, &fixed, &fixed, &ids).unwrap();
        assert_eq!(f1["hbond_present"]["triplet"], true);
        system.particles_mut().position[6][0] += 0.01;
        let f2 = acc.sample(&system, &moving, &fixed, &ids).unwrap();
        assert!((f2["rg_angstrom"].as_f64().unwrap() - 3_f64.sqrt() * 1.000001).abs() < 1e-12);
        let summary = acc.finish(&ids).unwrap();
        assert_eq!(summary["hbond_occupancy"]["triplet"], 0.5);
        for pair in summary["rmsf_amber_index_angstrom"].as_array().unwrap() {
            assert!((pair[1].as_f64().unwrap() - 0.5e-6 * 3_f64.sqrt()).abs() < 1e-12);
        }
    }
}
