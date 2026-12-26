// Gumol, an extensible molecular simulation engine
// Copyright (C) Gumol's contributors — BSD license
use std::collections::{BTreeSet, HashMap};
use std::f64;
use std::f64::consts::{FRAC_2_SQRT_PI, PI};
use std::ops::{Deref, Index, IndexMut, Range};
use std::sync::{RwLock, RwLockReadGuard, RwLockWriteGuard};

use rayon::prelude::*;

use soa_derive::StructOfArray;

use log::{info, warn};
use log_once::warn_once;

use crate::consts::FOUR_PI_EPSILON_0;
use crate::math::{erf, erfc};
use crate::sys::NeighborList;
use crate::utils::ThreadLocalVec;
use crate::{Array3, Complex, Matrix3, Vector3D};
use crate::{BondPath, PairRestriction};
use crate::{CellShape, Configuration, UnitCell};

use super::{CoulombicPotential, GlobalCache, GlobalPotential};

/// Below this charged-atom count, Ewald real-space uses the direct O(N²) path
/// because neighbor-list construction cost dominates.
const EWALD_CELL_LIST_THRESHOLD: usize = 2000;

/// 3D array with negative indexing on the first dimension, for use in Ewald
/// phase factors.
///
/// # Examples
///
///  ```ignore
///  let array = Ewald3DArray::zeros((-6..5, 8, 2));
///
///  // Negative numbers are allowed for indexing into the array, as long as
///  // they fit in the range
///  array[(-4, 2, 1)] = Complex::polar(1.2, 0.0);
///  array[(3, 0, 0)] = Complex::polar(2.2, 0.0);
///  ```
#[derive(Clone, Debug)]
struct Ewald3DArray {
    data: Array3<Complex>,
    offset: isize,
}

impl Ewald3DArray {
    /// Create an array of the given size, and initialize it with zeros
    pub fn zeros((range, j, k): (Range<isize>, usize, usize)) -> Ewald3DArray {
        let offset = -range.start;
        let i = (range.end + offset) as usize;
        Ewald3DArray {
            data: Array3::zeros((i, j, k)),
            offset: offset,
        }
    }

    /// Resize and fill the array with zeros if the new size does not match the
    /// old one.
    pub fn resize_if_different(&mut self, (range, j, k): (Range<isize>, usize, usize)) {
        self.offset = -range.start;
        let i = (range.end + self.offset) as usize;
        self.data.resize_if_different((i, j, k));
    }
}

impl Index<(isize, usize, usize)> for Ewald3DArray {
    type Output = Complex;
    fn index(&self, (i, j, k): (isize, usize, usize)) -> &Complex {
        let i = (i + self.offset) as usize;
        &self.data[(i, j, k)]
    }
}

impl IndexMut<(isize, usize, usize)> for Ewald3DArray {
    fn index_mut(&mut self, (i, j, k): (isize, usize, usize)) -> &mut Complex {
        let i = (i + self.offset) as usize;
        &mut self.data[(i, j, k)]
    }
}

/// Various parameters used by Ewald calculations.
///
/// They are grouped in a struct for easier passing as function arguments.
#[derive(Clone, Debug)]
pub struct EwaldParameters {
    /// Splitting parameter between k-space and real space
    pub alpha: f64,
    /// Cutoff radius in real space
    pub rc: f64,
    /// Number of points to use in k-space
    pub kmax: isize,
    /// Spherical cutoff in k-space
    pub kmax2: f64,
}

/// Various pre-factors used by Ewald computation
///
/// All of these factors only depend on the unit cell, and can be re-used if the
/// unit cell do not change.
///
/// Computing the factors account for the `\vec k = 0` and `k2 > kmax2` cases,
/// so iterating over the values in these vectors will give all the needed
/// k-points, and only them.
#[derive(Clone, Debug, StructOfArray)]
#[soa_derive(Clone)]
struct EwaldFactor {
    /// Index of the vector in k-space
    index: (isize, isize, isize),
    /// Energetic pre-factor: `4 π / V exp(- k² / (4 α²)) / k²`
    energy: f64,
    /// Electric field/force pre-factor: `8 π / V exp(- k² / (4 α²)) / k² \vec k / k`
    field: Vector3D,
    /// Virial pre-factor: `𝟙 - 2 (1 / k² + 1 / (4 α²)) \vec k ⊗ \vec k / k²`
    virial: Matrix3,
}

/// Compute the factors for the given `cell` and Ewald `parameters`
fn compute_ewald_factors(
    factors: &mut EwaldFactorVec,
    cell: &UnitCell,
    parameters: &EwaldParameters,
) {
    let kmax = parameters.kmax;
    let kmax3d = 4 * kmax * kmax * kmax + 6 * kmax * kmax + 3 * kmax;

    factors.clear();
    factors.reserve(kmax3d as usize);

    match cell.shape() {
        CellShape::Infinite => panic!("Ewald is not defined with infinite unit cell"),
        // Orthorhombic cells could use a dedicated k-vector builder (fewer
        // reciprocal lattice multiplies than the general triclinic path). The
        // triclinic loop is correct for orthorhombic geometry; defer until a
        // benchmark shows k-space setup as a measurable bottleneck.
        CellShape::Orthorhombic | CellShape::Triclinic => {
            compute_ewald_factors_triclinic(factors, cell, parameters);
        }
    }
}

fn compute_ewald_factors_triclinic(
    factors: &mut EwaldFactorVec,
    cell: &UnitCell,
    parameters: &EwaldParameters,
) {
    let alpha_sq_inv_fourth = 0.25 / (parameters.alpha * parameters.alpha);
    let four_pi_v = 4.0 * PI / cell.volume();

    let factor_from_k_vector = |k_vector: Vector3D, k2: f64, index: (isize, isize, isize)| {
        let energy = four_pi_v * f64::exp(-k2 * alpha_sq_inv_fourth) / k2;
        let field = 2.0 * energy * k_vector;
        let virial_factor = -2.0 * (1.0 / k2 + alpha_sq_inv_fourth);
        let virial = Matrix3::one() + virial_factor * k_vector.tensorial(&k_vector);
        let virial = energy * virial;

        return EwaldFactor {
            index,
            energy,
            field,
            virial,
        };
    };

    let kmax = parameters.kmax;
    // k-vectors with a positive `ikx`
    for ikx in 1..kmax {
        for iky in -kmax..kmax {
            for ikz in -kmax..kmax {
                let k_vector = cell.k_vector([ikx as f64, iky as f64, ikz as f64]);
                let k2 = k_vector.norm2();
                if k2 > parameters.kmax2 {
                    continue;
                }

                factors.push(factor_from_k_vector(k_vector, k2, (ikx, iky, ikz)));
            }
        }
    }

    // k-vectors with `ikx = 0`
    for iky in 1..kmax {
        for ikz in -kmax..kmax {
            let k_vector = cell.k_vector([0.0, iky as f64, ikz as f64]);
            let k2 = k_vector.norm2();
            if k2 > parameters.kmax2 {
                continue;
            }

            factors.push(factor_from_k_vector(k_vector, k2, (0, iky, ikz)));
        }
    }

    // k-vectors with `ikx = 0` and `ikz = 0`
    for ikz in 1..kmax {
        let k_vector = cell.k_vector([0.0, 0.0, ikz as f64]);
        let k2 = k_vector.norm2();
        if k2 > parameters.kmax2 {
            continue;
        }

        factors.push(factor_from_k_vector(k_vector, k2, (0, 0, ikz)));
    }
}

/// Ewald summation for coulombic interactions.
///
/// The Ewald summation is based on a separation of the coulombic potential `U`
/// in two parts, using the trivial identity:
///
/// $$ U(x) = U(x) \times (f(x) + 1) - U(x) \times f(x) $$
///
/// where `f` is the `erf` function. This leads to a separation of the
/// conditionally convergent coulombic sum into two absolutely convergent sums:
/// one in real space, and the other in Fourier or k-space. For more information
/// about this algorithm see [FS2002].
///
/// [FS2002] Frenkel, D. & Smith, B. Understanding molecular simulation. (Academic press, 2002).
///
/// # Examples
///
/// ```
/// # use gumol_core::sys::{Particle, Molecule, UnitCell, System};
/// # use gumol_core::energy::{Ewald, SharedEwald};
/// # use gumol_core::types::Vector3D;
/// let ewald = SharedEwald::new(
///     Ewald::new(/* cutoff */ 12.0, /* kmax */ 7, /* alpha */ None)
/// );
///
/// // Setup a system containing a NaCl pair
/// let mut system = System::with_cell(UnitCell::cubic(30.0));
///
/// let mut na = Particle::new("Na");
/// na.charge = 1.0;
/// na.position = Vector3D::new(0.0, 0.0, 0.0);
///
/// let mut cl = Particle::new("Cl");
/// cl.charge = -1.0;
/// cl.position = Vector3D::new(2.0, 0.0, 0.0);
///
/// system.add_molecule(Molecule::new(na));
/// system.add_molecule(Molecule::new(cl));
///
/// // Use Ewald summation for electrostatic interactions
/// system.set_coulomb_potential(Box::new(ewald));
///
/// println!("energy is {}", system.potential_energy());
/// ```
pub struct Ewald {
    /// Various Ewald parameters
    parameters: EwaldParameters,
    /// Ewald pre-factors, only depending on the system unit cell
    factors: EwaldFactorVec,
    /// Restriction scheme
    restriction: PairRestriction,
    /// Per-pair Coulomb factor. `0` removes the direct interaction and keeps
    /// only the reciprocal-space correction. Absent pairs use `restriction`.
    /// A 1–2 or 1–3 pair never consults this map.
    coulomb_scales: HashMap<(usize, usize), f64>,
    /// Fast per-atom membership mask for `coulomb_scales` to skip HashMap probes on unscaled pairs.
    coulomb_scale_mask: Vec<bool>,
    /// Cached exception pairs `(i, j, scale)` keyed by `(topology_revision, natoms)`.
    cached_exceptions: RwLock<Option<(u64, usize, Vec<(usize, usize, f64)>)>>,
    /// Cached phase factors (e^{i k r})
    eikr: Ewald3DArray,
    /// Fourier transform of the electrostatic density (\sum q_i e^{i k r})
    ///
    /// The vector contain the terms corresponding to the k-vectors in
    /// `self.factors.index`
    rho: Vec<Complex>,
    /// Caching the allocation for electric field calculation
    ///
    /// This will contain the electric field at each atom
    field: Vec<Vector3D>,
    /// Guard for cache invalidation of `self.factors`
    previous_cell: Option<UnitCell>,
    /// Update the cached quantities
    updater: Option<Box<dyn Fn(&mut Ewald) + Sync + Send>>,
    /// Cached neighbor list for real-space summation on large systems
    neighbor_list: RwLock<Option<NeighborList>>,
}

impl Clone for Ewald {
    fn clone(&self) -> Ewald {
        let cloned_nl =
            self.neighbor_list.read().expect("Ewald neighbor list lock is poisoned").clone();
        Ewald {
            parameters: self.parameters.clone(),
            factors: self.factors.clone(),
            restriction: self.restriction,
            coulomb_scales: self.coulomb_scales.clone(),
            coulomb_scale_mask: self.coulomb_scale_mask.clone(),
            cached_exceptions: RwLock::new(None),
            eikr: self.eikr.clone(),
            rho: self.rho.clone(),
            field: self.field.clone(),
            previous_cell: self.previous_cell,
            updater: None,
            neighbor_list: RwLock::new(cloned_nl),
        }
    }
}

impl Deref for Ewald {
    type Target = EwaldParameters;
    fn deref(&self) -> &EwaldParameters {
        &self.parameters
    }
}

impl Ewald {
    /// Create an Ewald summation using the given `cutoff` radius in real space,
    /// and `kmax` points in k-space (Fourier space). If `alpha` is None, then
    /// the default value of `π / cutoff` is used.
    pub fn new<I: Into<Option<f64>>>(cutoff: f64, kmax: usize, alpha: I) -> Ewald {
        let alpha = alpha.into().unwrap_or(PI / cutoff);
        if cutoff < 0.0 {
            panic!("the cutoff can not be negative in Ewald");
        } else if alpha < 0.0 {
            panic!("alpha can not be negative in Ewald");
        } else if kmax == 0 {
            panic!("kmax can not be 0 in Ewald");
        }

        let parameters = EwaldParameters {
            alpha: alpha,
            rc: cutoff,
            kmax: kmax as isize,
            kmax2: 0.0,
        };

        Ewald {
            parameters: parameters,
            restriction: PairRestriction::None,
            coulomb_scales: HashMap::new(),
            coulomb_scale_mask: Vec::new(),
            cached_exceptions: RwLock::new(None),
            factors: EwaldFactorVec::new(),
            eikr: Ewald3DArray::zeros((0..0, 0, 0)),
            rho: Vec::new(),
            field: Vec::new(),
            previous_cell: None,
            updater: None,
            neighbor_list: RwLock::new(None),
        }
    }

    /// Create an Ewald solver with the given real space `cutoff`, setting
    /// `alpha` and `kmax` to ensure that the energy is computed with the
    /// specified relative `accuracy`. The optimal parameter depends on the
    /// exact `configuration` used: both the total number of charges, and the
    /// unit cell.
    pub fn with_accuracy(cutoff: f64, accuracy: f64, configuration: &Configuration) -> Ewald {
        if cutoff < 0.0 {
            panic!("the cutoff can not be negative in Ewald");
        } else if accuracy < 0.0 {
            panic!("accuracy can not be negative in Ewald");
        } else if accuracy > 1.0 {
            warn!("accuracy is bigger than 1 in Ewald::with_precision");
        }

        // Compute squared total charge
        let mut q2 = 0.0;
        for charge in configuration.particles().charge {
            q2 += charge * charge;
        }
        q2 /= FOUR_PI_EPSILON_0;

        let natoms = configuration.size() as f64;
        let lengths = configuration.cell.lengths();
        let alpha = accuracy * f64::sqrt(natoms * cutoff * lengths[0] * lengths[1] * lengths[2])
            / (2.0 * q2);
        let alpha = if alpha >= 1.0 {
            (1.35 - 0.15 * f64::ln(accuracy)) / cutoff
        } else {
            f64::sqrt(-f64::ln(alpha)) / cutoff
        };

        let min_length = lengths.min();
        let error = |kmax| {
            let arg: f64 = PI * kmax / (alpha * min_length);
            FRAC_2_SQRT_PI * q2 * alpha / min_length / f64::sqrt(kmax * natoms)
                * f64::exp(-arg * arg)
        };

        let mut kmax = 1;
        while error(kmax as f64) > accuracy {
            kmax += 1;
        }

        info!(
            "Setting Ewald summation parameters: cutoff = {cutoff}, alpha = {alpha}, kmax = {kmax}"
        );

        Ewald::new(cutoff, kmax, alpha)
    }

    fn prepare(&mut self, cell: &UnitCell) {
        if let Some(ref prev_cell) = self.previous_cell {
            if cell == prev_cell {
                // Do not recompute
                return;
            }
        }
        self.previous_cell = Some(*cell);

        let max = cell.k_vector([1.0, 1.0, 1.0]).max() * self.parameters.kmax as f64;
        self.parameters.kmax2 = 1.0001 * max * max;

        let half_min_length = cell.lengths().min() / 2.0;
        if self.parameters.rc > half_min_length {
            warn_once!("The Ewald cutoff is too high for this unit cell, energy and forces might be wrong.");
        }
        if f64::exp(-self.parameters.alpha * half_min_length) > 0.05 {
            warn_once!(
"Ewald alpha parameter is too low for this unit cell, energy and forces might be wrong.
You can manually set alpha to a slightly higher value (current alpha is {})",
                self.parameters.alpha
            );
        }

        compute_ewald_factors(&mut self.factors, cell, &self.parameters);
    }

    /// Set the pair restriction scheme for real-space interactions.
    pub fn set_restriction(&mut self, restriction: PairRestriction) {
        self.restriction = restriction;
        *self.cached_exceptions.write().expect("Ewald exception cache lock poisoned") = None;
    }

    /// Replace the per-pair Coulomb scales.
    ///
    /// Keys are unordered atom indexes. The value is the fraction of the
    /// direct Coulomb interaction that remains. Amber electrostatic 1–4
    /// pairs use `1/SCEE`, which is `1/1.2` for ff14SB. A value of `0`
    /// excludes the direct interaction. 1–2 and 1–3 pairs ignore this table
    /// and follow [`set_restriction`](Self::set_restriction).
    pub fn set_coulomb_pair_scales(&mut self, scales: HashMap<(usize, usize), f64>) {
        let mut max_atom = 0usize;
        self.coulomb_scales = scales
            .into_iter()
            .map(|((i, j), scale)| {
                let key = if i < j { (i, j) } else { (j, i) };
                max_atom = max_atom.max(key.1 + 1);
                (key, scale)
            })
            .collect();
        self.coulomb_scale_mask.clear();
        self.coulomb_scale_mask.resize(max_atom, false);
        for &(i, j) in self.coulomb_scales.keys() {
            self.coulomb_scale_mask[i] = true;
            self.coulomb_scale_mask[j] = true;
        }
        *self.cached_exceptions.write().expect("Ewald exception cache lock poisoned") = None;
    }

    /// Coulomb scale for atoms `i` and `j`.
    ///
    /// `1` is the full direct interaction. `0` cancels it, leaving the
    /// reciprocal-space correction that makes the net pair energy zero.
    #[inline]
    pub(crate) fn coulomb_pair_scale(
        &self,
        configuration: &Configuration,
        i: usize,
        j: usize,
    ) -> f64 {
        let path = configuration.bond_path(i, j);
        let bonded =
            matches!(path, BondPath::OneBond | BondPath::TwoBonds | BondPath::SameParticle);
        if !bonded
            && i < self.coulomb_scale_mask.len()
            && j < self.coulomb_scale_mask.len()
            && self.coulomb_scale_mask[i]
            && self.coulomb_scale_mask[j]
        {
            let key = if i < j { (i, j) } else { (j, i) };
            if let Some(&scale) = self.coulomb_scales.get(&key) {
                return scale;
            }
        }
        let info = self.restriction.information(path);
        if info.excluded {
            0.0
        } else {
            info.scaling
        }
    }
}

/// Real space part of the summation
impl Ewald {
    /// Real-space energy of one pair.
    ///
    /// `scale` is the fraction of the bare Coulomb interaction
    /// \(q_i q_j / (4\pi\epsilon_0 r)\) that this pair should contribute. The
    /// reciprocal sum still contains the full pair, so the real-space term is
    /// \(C (s - \mathrm{erf}(\alpha r)) / r\) with
    /// \(C = q_i q_j / (4\pi\epsilon_0)\). `s = 1` is the erfc form. `s = 0`
    /// cancels the reciprocal contribution. Amber 1–4 electrostatics use
    /// `s = 1/SCEE`.
    #[allow(clippy::float_cmp)]
    #[inline]
    pub(crate) fn real_space_energy_pair(&self, scale: f64, qiqj: f64, r: f64) -> f64 {
        if r > self.rc && scale == 1.0 {
            return 0.0;
        }

        let coulomb = qiqj / FOUR_PI_EPSILON_0;
        if scale == 1.0 {
            coulomb * erfc(self.alpha * r) / r
        } else if scale == 0.0 {
            -coulomb * erf(self.alpha * r) / r
        } else {
            coulomb * (scale - erf(self.alpha * r)) / r
        }
    }

    /// Real-space force magnitude of one pair, in the convention
    /// \(\vec F_i \mathrel{+}= f \vec r_{ij}\) with
    /// \(\vec r_{ij} = \vec r_i - \vec r_j\).
    ///
    /// See [`real_space_energy_pair`](Self::real_space_energy_pair) for `scale`.
    #[allow(clippy::float_cmp)]
    #[inline]
    pub(crate) fn real_space_force_pair(&self, scale: f64, qiqj: f64, r: f64) -> f64 {
        if r > self.rc && scale == 1.0 {
            return 0.0;
        }

        let coulomb = qiqj / FOUR_PI_EPSILON_0;
        let damping = self.alpha * FRAC_2_SQRT_PI * f64::exp(-self.alpha * self.alpha * r * r);
        if scale == 1.0 {
            coulomb / (r * r) * (damping + erfc(self.alpha * r) / r)
        } else if scale == 0.0 {
            coulomb / (r * r) * (damping - erf(self.alpha * r) / r)
        } else {
            coulomb / (r * r) * (damping + (scale - erf(self.alpha * r)) / r)
        }
    }

    /// Count atoms with non-zero charge.
    fn n_charged(configuration: &Configuration) -> usize {
        configuration.particles().charge.iter().filter(|&&q| q != 0.0).count()
    }

    fn uses_neighbor_list(configuration: &Configuration) -> bool {
        Self::n_charged(configuration) >= EWALD_CELL_LIST_THRESHOLD
    }

    /// Candidate exception pairs independent of the spatial neighbor list.
    /// The actual scale is checked again for each candidate, including map
    /// overrides and shortest-path restrictions in rings.
    fn exception_pairs(&self, configuration: &Configuration) -> BTreeSet<(usize, usize)> {
        let mut pairs = BTreeSet::new();
        let mut insert = |i: usize, j: usize| {
            if i != j && i < configuration.size() && j < configuration.size() {
                let _ = pairs.insert(if i < j { (i, j) } else { (j, i) });
            }
        };
        for &(i, j) in self.coulomb_scales.keys() {
            insert(i, j);
        }
        for molecule in configuration.molecules() {
            if self.restriction == PairRestriction::InterMolecular {
                for i in molecule.indexes() {
                    for j in (i + 1)..molecule.end() {
                        insert(i, j);
                    }
                }
                continue;
            }
            if matches!(
                self.restriction,
                PairRestriction::Exclude12
                    | PairRestriction::Exclude13
                    | PairRestriction::Exclude14
                    | PairRestriction::Scale14(_)
            ) {
                for bond in molecule.bonds() {
                    insert(bond.i(), bond.j());
                }
            }
            if matches!(
                self.restriction,
                PairRestriction::Exclude13
                    | PairRestriction::Exclude14
                    | PairRestriction::Scale14(_)
            ) {
                for angle in molecule.angles() {
                    insert(angle.i(), angle.k());
                }
            }
            if matches!(self.restriction, PairRestriction::Exclude14 | PairRestriction::Scale14(_))
            {
                for dihedral in molecule.dihedrals() {
                    insert(dihedral.i(), dihedral.m());
                }
            }
        }
        pairs
    }

    pub(crate) fn device_exception_pairs(
        &self,
        configuration: &Configuration,
    ) -> Option<Vec<(usize, usize)>> {
        // Molecule-wide restrictions can require quadratically many exceptions.
        // Keep their original scan without allocating a quadratic pair list.
        if matches!(
            self.restriction,
            PairRestriction::IntraMolecular | PairRestriction::InterMolecular
        ) {
            None
        } else {
            Some(self.exception_pairs(configuration).into_iter().collect())
        }
    }

    /// Visit only exceptions outside the physical cutoff. Neighbor lists may
    /// contain a skin beyond that cutoff, so those entries are skipped in the
    /// ordinary neighbor loop to avoid counting them twice.
    fn outside_exceptions(
        &self,
        configuration: &Configuration,
        mut apply: impl FnMut(usize, usize, f64, Vector3D),
    ) {
        let rev = configuration.topology_revision();
        let natoms = configuration.size();
        let rc2 = self.rc * self.rc;
        let charges = configuration.particles().charge;
        {
            let guard = self.cached_exceptions.read().expect("Ewald exception cache lock poisoned");
            if let Some((cached_rev, cached_n, ref pairs)) = *guard {
                if cached_rev == rev && cached_n == natoms {
                    for &(i, j, scale) in pairs {
                        if charges[i] == 0.0 || charges[j] == 0.0 {
                            continue;
                        }
                        let rij = configuration.nearest_image(i, j);
                        if rij.norm2() > rc2 {
                            apply(i, j, scale, rij);
                        }
                    }
                    return;
                }
            }
        }
        let mut built = Vec::new();
        for (i, j) in self.exception_pairs(configuration) {
            let scale = self.coulomb_pair_scale(configuration, i, j);
            if scale.to_bits() != 1.0_f64.to_bits() {
                built.push((i, j, scale));
            }
        }
        for &(i, j, scale) in &built {
            if charges[i] == 0.0 || charges[j] == 0.0 {
                continue;
            }
            let rij = configuration.nearest_image(i, j);
            if rij.norm2() > rc2 {
                apply(i, j, scale, rij);
            }
        }
        *self.cached_exceptions.write().expect("Ewald exception cache lock poisoned") =
            Some((rev, natoms, built));
    }

    /// Access the cached neighbor list at the Ewald real-space cutoff,
    /// updating it only when step count or displacement requires a rebuild.
    fn with_neighbor_list<F, R>(&self, configuration: &Configuration, f: F) -> R
    where
        F: FnOnce(&NeighborList) -> R,
    {
        let mut guard = self.neighbor_list.write().expect("Ewald neighbor list lock is poisoned");
        let neighbor_list = guard.get_or_insert_with(|| NeighborList::new(self.rc));
        neighbor_list.update(configuration);
        f(neighbor_list)
    }

    /// Generation of the cached real-space neighbor list, if initialized.
    #[doc(hidden)]
    pub fn neighbor_list_generation(&self) -> Option<u64> {
        self.neighbor_list
            .read()
            .expect("Ewald neighbor list lock is poisoned")
            .as_ref()
            .map(NeighborList::generation)
    }

    /// Real space contribution to the energy
    pub(crate) fn real_space_energy(&self, configuration: &Configuration) -> f64 {
        if Self::uses_neighbor_list(configuration) {
            self.real_space_energy_neighbor_list(configuration)
        } else {
            self.real_space_energy_all_pairs(configuration)
        }
    }

    fn real_space_energy_all_pairs(&self, configuration: &Configuration) -> f64 {
        let natoms = configuration.size();
        let charges = configuration.particles().charge;

        let energies = (0..natoms).into_par_iter().map(|i| {
            let mut local_energy = 0.0;
            let qi = charges[i];
            if qi == 0.0 {
                return 0.0;
            }

            for j in i + 1..natoms {
                let qj = charges[j];
                if qj == 0.0 {
                    continue;
                }

                let scale = self.coulomb_pair_scale(configuration, i, j);

                let r = configuration.nearest_image(i, j).norm();
                local_energy += self.real_space_energy_pair(scale, qi * qj, r);
            }

            local_energy
        });
        return energies.sum();
    }

    fn real_space_energy_neighbor_list(&self, configuration: &Configuration) -> f64 {
        // IntraMolecular excludes arbitrary inter-molecular pairs, so its
        // exception set can span the whole system.
        if self.restriction == PairRestriction::IntraMolecular {
            return self.real_space_energy_all_pairs(configuration);
        }
        let charges = configuration.particles().charge;

        let local: f64 = self.with_neighbor_list(configuration, |neighbor_list| {
            neighbor_list.sum_pairs(|&(i, j)| {
                let qi = charges[i];
                let qj = charges[j];
                if qi == 0.0 || qj == 0.0 {
                    return 0.0;
                }

                let scale = self.coulomb_pair_scale(configuration, i, j);

                let r = configuration.nearest_image(i, j).norm();
                if r > self.rc {
                    return 0.0;
                }
                self.real_space_energy_pair(scale, qi * qj, r)
            })
        });
        let mut outside = 0.0;
        self.outside_exceptions(configuration, |i, j, scale, rij| {
            outside += self.real_space_energy_pair(scale, charges[i] * charges[j], rij.norm());
        });
        local + outside
    }

    /// Direct O(N²) real-space Ewald energy. Exposed for regression tests.
    #[doc(hidden)]
    pub fn real_space_energy_direct(&self, configuration: &Configuration) -> f64 {
        self.real_space_energy_all_pairs(configuration)
    }

    /// Real-space Ewald energy computed via a temporary cell-linked neighbor list.
    #[doc(hidden)]
    pub fn real_space_energy_with_neighbor_list(&self, configuration: &Configuration) -> f64 {
        self.real_space_energy_neighbor_list(configuration)
    }

    /// Real space contribution to the forces
    pub(crate) fn real_space_forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        if Self::uses_neighbor_list(configuration) {
            self.real_space_forces_neighbor_list(configuration, forces);
        } else {
            self.real_space_forces_all_pairs(configuration, forces);
        }
    }

    fn real_space_forces_all_pairs(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        assert_eq!(forces.len(), configuration.size());

        let natoms = configuration.size();
        let charges = configuration.particles().charge;
        // Each thread (and not each iteration of the loop below) get its own
        // storage in a `ThreadLocalVec`.
        let thread_local_forces = ThreadLocalVec::with_size(natoms);

        (0..natoms).into_par_iter().for_each(|i| {
            // Get the thread local forces Vec
            let mut forces = thread_local_forces.borrow_mut();

            let mut force_i = Vector3D::zero();
            let qi = charges[i];
            if qi == 0.0 {
                return;
            }

            for j in i + 1..natoms {
                let qj = charges[j];
                if qj == 0.0 {
                    continue;
                }

                let scale = self.coulomb_pair_scale(configuration, i, j);

                let rij = configuration.nearest_image(i, j);
                let force = self.real_space_force_pair(scale, qi * qj, rij.norm()) * rij;
                force_i += force;
                forces[j] -= force;
            }
            forces[i] += force_i;
        });

        // At this point all the forces are computed, but the results are
        // scattered across all thread local Vec, here we gather them.
        thread_local_forces.sum_into(forces);
    }

    fn real_space_forces_neighbor_list(
        &self,
        configuration: &Configuration,
        forces: &mut [Vector3D],
    ) {
        assert_eq!(forces.len(), configuration.size());
        if self.restriction == PairRestriction::IntraMolecular {
            self.real_space_forces_all_pairs(configuration, forces);
            return;
        }

        let charges = configuration.particles().charge;
        let thread_local_forces = ThreadLocalVec::with_size(configuration.size());
        let rc2 = self.rc * self.rc;
        let alpha = self.alpha;
        let alpha2 = alpha * alpha;
        let alpha_pref = alpha * FRAC_2_SQRT_PI;
        let inv_4pi_eps0 = 1.0 / FOUR_PI_EPSILON_0;

        self.with_neighbor_list(configuration, |neighbor_list| {
            neighbor_list.pairs_slice().par_chunks(512).for_each(|pairs| {
                let mut forces = thread_local_forces.borrow_mut();
                for &(i, j) in pairs {
                    let qi = charges[i];
                    let qj = charges[j];
                    if qi == 0.0 || qj == 0.0 {
                        continue;
                    }

                    let rij = configuration.nearest_image(i, j);
                    let r2 = rij.norm2();
                    if r2 > rc2 {
                        continue;
                    }
                    let scale = self.coulomb_pair_scale(configuration, i, j);
                    let r = r2.sqrt();
                    let inv_r = 1.0 / r;
                    let ar = alpha * r;
                    let damping = alpha_pref * f64::exp(-alpha2 * r2);
                    let coulomb = (qi * qj) * inv_4pi_eps0;
                    let scalar = if scale == 1.0 {
                        coulomb / r2 * (damping + erfc(ar) * inv_r)
                    } else if scale == 0.0 {
                        coulomb / r2 * (damping - erf(ar) * inv_r)
                    } else {
                        coulomb / r2 * (damping + (scale - erf(ar)) * inv_r)
                    };
                    let force = scalar * rij;
                    forces[i] += force;
                    forces[j] -= force;
                }
            });
        });

        thread_local_forces.sum_into(forces);
        self.outside_exceptions(configuration, |i, j, scale, rij| {
            let force =
                self.real_space_force_pair(scale, charges[i] * charges[j], rij.norm()) * rij;
            forces[i] += force;
            forces[j] -= force;
        });
    }

    /// Direct O(N²) real-space Ewald forces. Exposed for regression tests.
    #[doc(hidden)]
    pub fn real_space_forces_direct(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        forces.fill(Vector3D::zero());
        self.real_space_forces_all_pairs(configuration, forces);
    }

    /// Real-space Ewald forces computed via a temporary cell-linked neighbor list.
    #[doc(hidden)]
    pub fn real_space_forces_with_neighbor_list(
        &self,
        configuration: &Configuration,
        forces: &mut [Vector3D],
    ) {
        forces.fill(Vector3D::zero());
        self.real_space_forces_neighbor_list(configuration, forces);
    }

    /// Real space contribution to the atomic virial
    pub(crate) fn real_space_atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        if Self::uses_neighbor_list(configuration) {
            self.real_space_atomic_virial_neighbor_list(configuration)
        } else {
            self.real_space_atomic_virial_all_pairs(configuration)
        }
    }

    fn real_space_atomic_virial_all_pairs(&self, configuration: &Configuration) -> Matrix3 {
        let natoms = configuration.size();
        let charges = configuration.particles().charge;

        let virial = (0..natoms).into_par_iter().map(|i| {
            let qi = charges[i];
            if qi == 0.0 {
                return Matrix3::zero();
            }
            let mut local_virial = Matrix3::zero();

            for j in i + 1..natoms {
                let qj = charges[j];
                if qj == 0.0 {
                    continue;
                }

                let scale = self.coulomb_pair_scale(configuration, i, j);

                let rij = configuration.nearest_image(i, j);
                let force = self.real_space_force_pair(scale, qi * qj, rij.norm()) * rij;
                local_virial += force.tensorial(&rij);
            }
            local_virial
        });
        return virial.sum();
    }

    fn real_space_atomic_virial_neighbor_list(&self, configuration: &Configuration) -> Matrix3 {
        if self.restriction == PairRestriction::IntraMolecular {
            return self.real_space_atomic_virial_all_pairs(configuration);
        }
        let charges = configuration.particles().charge;

        let local: Matrix3 = self.with_neighbor_list(configuration, |neighbor_list| {
            neighbor_list.sum_pairs(|&(i, j)| {
                let qi = charges[i];
                let qj = charges[j];
                if qi == 0.0 || qj == 0.0 {
                    return Matrix3::zero();
                }

                let scale = self.coulomb_pair_scale(configuration, i, j);

                let rij = configuration.nearest_image(i, j);
                if rij.norm() > self.rc {
                    return Matrix3::zero();
                }
                let force = self.real_space_force_pair(scale, qi * qj, rij.norm()) * rij;
                force.tensorial(&rij)
            })
        });
        let mut outside = Matrix3::zero();
        self.outside_exceptions(configuration, |i, j, scale, rij| {
            let force =
                self.real_space_force_pair(scale, charges[i] * charges[j], rij.norm()) * rij;
            outside += force.tensorial(&rij);
        });
        local + outside
    }

    /// Direct O(N²) real-space Ewald atomic virial. Exposed for regression tests.
    #[doc(hidden)]
    pub fn real_space_atomic_virial_direct(&self, configuration: &Configuration) -> Matrix3 {
        self.real_space_atomic_virial_all_pairs(configuration)
    }

    /// Real-space Ewald atomic virial computed via a temporary cell-linked neighbor list.
    #[doc(hidden)]
    pub fn real_space_atomic_virial_with_neighbor_list(
        &self,
        configuration: &Configuration,
    ) -> Matrix3 {
        self.real_space_atomic_virial_neighbor_list(configuration)
    }

    /// Real space contribution to the molecular virial
    pub(crate) fn real_space_molecular_virial(&self, configuration: &Configuration) -> Matrix3 {
        let charges = configuration.particles().charge;
        let virial = configuration.molecules().enumerate().par_bridge().map(|(i, molecule_i)| {
            let mut local_virial = Matrix3::zero();
            let ri = molecule_i.center_of_mass();

            for molecule_j in configuration.molecules().skip(i + 1) {
                let rj = molecule_j.center_of_mass();
                let mut r_ij = ri - rj;
                configuration.cell.vector_image(&mut r_ij);

                for part_a in molecule_i.indexes() {
                    let q_a = charges[part_a];
                    if q_a == 0.0 {
                        continue;
                    }

                    for part_b in molecule_j.indexes() {
                        let q_b = charges[part_b];
                        if q_b == 0.0 {
                            continue;
                        }

                        let scale = self.coulomb_pair_scale(configuration, part_a, part_b);

                        let r_ab = configuration.nearest_image(part_a, part_b);
                        let force =
                            self.real_space_force_pair(scale, q_a * q_b, r_ab.norm()) * r_ab;
                        let w_ab = force.tensorial(&r_ab);
                        local_virial += w_ab * (r_ab * r_ij) / r_ab.norm2();
                    }
                }
            }
            return local_virial;
        });

        return virial.sum();
    }

    pub(crate) fn real_space_move_molecule_cost(
        &self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64 {
        let mut old_energy = 0.0;
        let mut new_energy = 0.0;

        let charges = configuration.particles().charge;
        let positions = configuration.particles().position;

        // Iterate over all interactions between a particle in the moved
        // molecule and a particle in another molecule
        let molecule = configuration.molecule(molecule_id);
        for (i, part_i) in molecule.indexes().enumerate() {
            let qi = charges[part_i];
            if qi == 0.0 {
                continue;
            }

            for (_, other_molecule) in
                configuration.molecules().enumerate().filter(|(id, _)| molecule_id != *id)
            {
                for part_j in other_molecule.indexes() {
                    let qj = charges[part_j];
                    if qj == 0.0 {
                        continue;
                    }

                    let old_r = configuration.distance(part_i, part_j);
                    let new_r = configuration.cell.distance(&new_positions[i], &positions[part_j]);

                    let scale = self.coulomb_pair_scale(configuration, part_i, part_j);

                    old_energy += self.real_space_energy_pair(scale, qi * qj, old_r);
                    new_energy += self.real_space_energy_pair(scale, qi * qj, new_r);
                }
            }
        }

        return new_energy - old_energy;
    }
}

/// Self-interaction correction
impl Ewald {
    /// Self-interaction contribution to the energy
    pub(crate) fn self_energy(&self, configuration: &Configuration) -> f64 {
        let q2 = configuration.particles().charge.iter().map(|q| q * q).sum::<f64>();
        return -self.alpha / f64::sqrt(PI) * q2 / FOUR_PI_EPSILON_0;
    }
}

/// k-space part of the summation
impl Ewald {
    /// Compute the Fourier transform of the electrostatic density
    fn eik_dot_r(&mut self, configuration: &Configuration) {
        let natoms = configuration.size();
        let range = -self.kmax..(self.kmax + 1);
        self.eikr.resize_if_different((range, 3, natoms));
        self.rho.clear();

        let positions = configuration.particles().position;
        let charges = configuration.particles().charge;

        // do the k = -1, 0, 1 cases first
        for spatial in 0..3 {
            let mut k_idx = [0.0, 0.0, 0.0];
            k_idx[spatial] = 1.0;
            let k_vector = configuration.cell.k_vector(k_idx);
            for i in 0..natoms {
                self.eikr[(0, spatial, i)] = Complex::cartesian(1.0, 0.0);
                self.eikr[(1, spatial, i)] = Complex::polar(1.0, k_vector * positions[i]);
                self.eikr[(-1, spatial, i)] = self.eikr[(1, spatial, i)].conj();
            }
        }

        // compute the other values of k by recursion
        for spatial in 0..3 {
            for k in 2..(self.kmax + 1) {
                for i in 0..natoms {
                    self.eikr[(k, spatial, i)] =
                        self.eikr[(k - 1, spatial, i)] * self.eikr[(1, spatial, i)];
                    self.eikr[(-k, spatial, i)] = self.eikr[(k, spatial, i)].conj();
                }
            }
        }

        for &(ikx, iky, ikz) in &self.factors.index {
            let mut partial = Complex::zero();
            for i in 0..natoms {
                let phi = self.eikr[(ikx, 0, i)] * self.eikr[(iky, 1, i)] * self.eikr[(ikz, 2, i)];
                partial += charges[i] * phi;
            }
            self.rho.push(partial);
        }
    }

    /// k-space contribution to the energy
    fn k_space_energy(&mut self, configuration: &Configuration) -> f64 {
        self.eik_dot_r(configuration);

        let energy = self
            .factors
            .energy
            .par_iter()
            .zip_eq(&self.rho)
            .map(|(factor, rho)| factor * rho.norm2())
            .sum::<f64>();

        return energy / FOUR_PI_EPSILON_0;
    }

    /// k-space contribution to the forces
    fn k_space_forces(&mut self, configuration: &Configuration, forces: &mut [Vector3D]) {
        assert_eq!(forces.len(), configuration.size());
        self.eik_dot_r(configuration);

        let natoms = configuration.size();
        self.field.clear();
        self.field.resize(natoms, Vector3D::zero());

        let thread_local_field = ThreadLocalVec::with_size(natoms);
        self.factors
            .index
            .par_iter()
            .zip_eq(&self.factors.field)
            .zip_eq(&self.rho)
            .for_each(|((&(ikx, iky, ikz), factor), rho)| {
                let mut field = thread_local_field.borrow_mut();
                for i in 0..natoms {
                    let eikr =
                        self.eikr[(ikx, 0, i)] * self.eikr[(iky, 1, i)] * self.eikr[(ikz, 2, i)];
                    let partial = eikr * rho.conj();
                    field[i] += partial.imag() * factor;
                }
            });

        thread_local_field.sum_into(&mut self.field);

        let charges = configuration.particles().charge;
        for (force, &charge, field) in zip!(&mut *forces, charges, &self.field) {
            *force += charge * field / FOUR_PI_EPSILON_0;
        }
    }

    /// k-space contribution to the atomic virial
    fn k_space_atomic_virial(&mut self, configuration: &Configuration) -> Matrix3 {
        self.eik_dot_r(configuration);

        let virial = self
            .factors
            .virial
            .par_iter()
            .zip_eq(&self.rho)
            .map(|(factor, rho)| rho.norm2() * factor)
            .sum::<Matrix3>();

        return virial / FOUR_PI_EPSILON_0;
    }

    /// k-space contribution to the molecular virial
    fn k_space_molecular_virial(&mut self, configuration: &Configuration) -> Matrix3 {
        let atomic = self.k_space_atomic_virial(configuration);

        let mut forces = vec![Vector3D::zero(); configuration.size()];
        self.k_space_forces(configuration, &mut forces);

        let positions = configuration.particles().position;
        let mut correction = Matrix3::zero();
        for molecule in configuration.molecules() {
            let com = molecule.center_of_mass();
            for i in molecule.indexes() {
                let di = positions[i] - com;
                correction += forces[i].tensorial(&di);
            }
        }

        return atomic - correction;
    }

    /// Compute the Fourier transform of the electrostatic density changes
    /// while moving the molecule with the given `molecule_id` to
    /// `new_positions`
    fn delta_rho_move_rigid_molecules(
        &mut self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> Vec<Complex> {
        let molecule = configuration.molecule(molecule_id);
        let mut new_energy_ikr =
            Ewald3DArray::zeros((-self.kmax..(self.kmax + 1), 3, molecule.size()));

        // Do the k=0, 1 cases first
        for spatial in 0..3 {
            let mut k_idx = [0.0, 0.0, 0.0];
            k_idx[spatial] = 1.0;
            let k_vector = configuration.cell.k_vector(k_idx);
            for i in 0..molecule.size() {
                new_energy_ikr[(0, spatial, i)] = Complex::cartesian(1.0, 0.0);
                new_energy_ikr[(1, spatial, i)] = Complex::polar(1.0, k_vector * new_positions[i]);
                new_energy_ikr[(-1, spatial, i)] = new_energy_ikr[(1, spatial, i)].conj();
            }
        }

        // Use recursive definition for computing the factor for all the other values of k.
        for spatial in 0..3 {
            for k in 2..(self.kmax + 1) {
                for i in 0..molecule.size() {
                    new_energy_ikr[(k, spatial, i)] =
                        new_energy_ikr[(k - 1, spatial, i)] * new_energy_ikr[(1, spatial, i)];
                    new_energy_ikr[(-k, spatial, i)] = new_energy_ikr[(k, spatial, i)].conj();
                }
            }
        }

        let mut delta = Vec::new();
        let charges = configuration.particles().charge;
        for &(ikx, iky, ikz) in &self.factors.index {
            let mut partial = Complex::zero();
            for (i, part_i) in molecule.indexes().enumerate() {
                let old_phi = self.eikr[(ikx, 0, part_i)]
                    * self.eikr[(iky, 1, part_i)]
                    * self.eikr[(ikz, 2, part_i)];

                let new_phi = new_energy_ikr[(ikx, 0, i)]
                    * new_energy_ikr[(iky, 1, i)]
                    * new_energy_ikr[(ikz, 2, i)];

                partial += charges[part_i] * (new_phi - old_phi);
            }
            delta.push(partial);
        }

        return delta;
    }

    fn k_space_move_molecule_cost(
        &mut self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64 {
        let mut old_energy = 0.0;
        for (factor, &rho) in zip!(&self.factors.energy, &self.rho) {
            old_energy += factor * rho.norm2();
        }
        old_energy /= FOUR_PI_EPSILON_0;

        let delta_rho =
            self.delta_rho_move_rigid_molecules(configuration, molecule_id, new_positions);

        let mut new_energy = 0.0;
        for (factor, &rho, &delta) in zip!(&self.factors.energy, &self.rho, &delta_rho) {
            new_energy += factor * (rho + delta).norm2();
        }
        new_energy /= FOUR_PI_EPSILON_0;

        self.updater = Some(Box::new(move |ewald: &mut Ewald| {
            for (rho, &delta) in zip!(&mut ewald.rho, &delta_rho) {
                *rho += delta;
            }
        }));

        return new_energy - old_energy;
    }
}

/// Thread-sade wrapper around Ewald implementing `CoulombicPotential`.
///
/// This wrapper allow to share a Ewald solver between threads (make it `Send
/// + Sync`) while still using caching in Monte Carlo simulations (with
///   interior mutability).
pub struct SharedEwald(RwLock<Ewald>);

impl SharedEwald {
    /// Wrap `ewald` in a thread-safe structure.
    ///
    /// # Example
    /// ```
    /// # use gumol_core::energy::{Ewald, SharedEwald, CoulombicPotential};
    /// let ewald = SharedEwald::new(Ewald::new(12.5, 10, None));
    /// let boxed: Box<dyn CoulombicPotential> = Box::new(ewald);
    /// ```
    pub fn new(ewald: Ewald) -> SharedEwald {
        SharedEwald(RwLock::new(ewald))
    }

    /// Get read access to the underlying Ewald solver
    fn read(&self) -> RwLockReadGuard<'_, Ewald> {
        // The lock should never be poisoned, because any panic will unwind
        // and finish the simulation.
        self.0.read().expect("Ewald lock is poisoned")
    }

    /// Get write access to the underlying Ewald solver
    fn write(&self) -> RwLockWriteGuard<'_, Ewald> {
        // The lock should never be poisoned, because any panic will unwind
        // and finish the simulation.
        self.0.write().expect("Ewald lock is poisoned")
    }
}

impl Clone for SharedEwald {
    fn clone(&self) -> SharedEwald {
        SharedEwald::new(self.read().clone())
    }
}

impl GlobalPotential for SharedEwald {
    fn cutoff(&self) -> Option<f64> {
        Some(self.read().rc)
    }

    fn energy(&self, configuration: &Configuration) -> f64 {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        let real = ewald.real_space_energy(configuration);
        let self_e = ewald.self_energy(configuration);
        let k_space = ewald.k_space_energy(configuration);
        return real + self_e + k_space;
    }

    fn forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        assert_eq!(forces.len(), configuration.size());
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);

        ewald.real_space_forces(configuration, forces);
        // No self force
        ewald.k_space_forces(configuration, forces);
    }

    fn atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        let real = ewald.real_space_atomic_virial(configuration);
        // No self virial
        let k_space = ewald.k_space_atomic_virial(configuration);
        return real + k_space;
    }

    fn molecular_virial(&self, configuration: &Configuration) -> Matrix3 {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        let real = ewald.real_space_molecular_virial(configuration);
        // No self virial
        let k_space = ewald.k_space_molecular_virial(configuration);
        return real + k_space;
    }
}

impl CoulombicPotential for SharedEwald {
    fn set_restriction(&mut self, restriction: PairRestriction) {
        self.write().restriction = restriction;
    }

    fn real_space_kernel(&self) -> Option<crate::energy::RealSpaceKernel> {
        let ewald = self.read();
        Some(crate::energy::RealSpaceKernel::Ewald {
            alpha: ewald.alpha,
            cutoff: ewald.rc,
        })
    }

    fn coulomb_scale(&self, configuration: &Configuration, i: usize, j: usize) -> f64 {
        self.read().coulomb_pair_scale(configuration, i, j)
    }

    fn real_space_exception_pairs(
        &self,
        configuration: &Configuration,
    ) -> Option<Vec<(usize, usize)>> {
        self.read().device_exception_pairs(configuration)
    }

    #[allow(clippy::float_cmp)]
    fn real_space_scale_delta(&self, qiqj: f64, distance: f64, scale: f64) -> (f64, f64) {
        if scale == 1.0 {
            return (0.0, 0.0);
        }
        let ewald = self.read();
        let energy = ewald.real_space_energy_pair(scale, qiqj, distance)
            - ewald.real_space_energy_pair(1.0, qiqj, distance);
        let force = ewald.real_space_force_pair(scale, qiqj, distance)
            - ewald.real_space_force_pair(1.0, qiqj, distance);
        (energy, force)
    }

    fn add_reciprocal_forces(&self, configuration: &Configuration, forces: &mut [Vector3D]) {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        ewald.k_space_forces(configuration, forces);
    }

    fn reciprocal_energy(&self, configuration: &Configuration) -> f64 {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        ewald.self_energy(configuration) + ewald.k_space_energy(configuration)
    }

    fn reciprocal_atomic_virial(&self, configuration: &Configuration) -> Matrix3 {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        ewald.k_space_atomic_virial(configuration)
    }
}

impl GlobalCache for SharedEwald {
    fn move_molecule_cost(
        &self,
        configuration: &Configuration,
        molecule_id: usize,
        new_positions: &[Vector3D],
    ) -> f64 {
        let mut ewald = self.write();
        ewald.prepare(&configuration.cell);
        let real = ewald.real_space_move_molecule_cost(configuration, molecule_id, new_positions);
        /* No self cost */
        let k_space = ewald.k_space_move_molecule_cost(configuration, molecule_id, new_positions);
        return real + k_space;
    }

    fn update(&self) {
        let mut ewald = self.write();
        if ewald.updater.is_some() {
            let mut updater = None;
            ::std::mem::swap(&mut updater, &mut ewald.updater);
            let updater = updater.unwrap();
            updater(&mut ewald);
        }
    }
}

#[cfg(test)]
mod tests {
    pub use super::*;
    use crate::utils::system_from_xyz;
    use crate::System;

    #[test]
    fn device_exception_candidates_cover_dense_scales_and_keep_order() {
        use crate::{CoulombicPotential, Molecule, Particle, UnitCell};
        let mut system = System::with_cell(UnitCell::cubic(40.0));
        for _ in 0..2 {
            let mut molecule = Molecule::new(Particle::new("C"));
            for i in 0..4 {
                molecule.add_particle_bonded_to(i, Particle::new("C"));
            }
            system.add_molecule(molecule);
        }
        let _ = system.add_bond(0, 4); // Ring paths must use their shortest route.
        let scales = HashMap::from([
            ((0, 1), 0.9),
            ((8, 0), 0.4),
            ((5, 8), 0.7),
            ((5, 9), 0.2),
            ((1, 9), 1.0),
        ]);
        for restriction in [
            PairRestriction::None,
            PairRestriction::InterMolecular,
            PairRestriction::IntraMolecular,
            PairRestriction::Exclude12,
            PairRestriction::Exclude13,
            PairRestriction::Exclude14,
            PairRestriction::Scale14(0.5),
        ] {
            let mut ewald = Ewald::new(10.0, 12, 0.3);
            ewald.restriction = restriction;
            ewald.set_coulomb_pair_scales(scales.clone());
            let mut solvers: Vec<Box<dyn CoulombicPotential>> =
                vec![Box::new(SharedEwald::new(ewald))];
            #[cfg(feature = "pme")]
            {
                let mut pme = crate::Pme::new(10.0, 1.0, 6, 0.3);
                pme.set_restriction(restriction);
                pme.set_coulomb_pair_scales(scales.clone());
                solvers.push(Box::new(crate::SharedPme::new(pme)));
            }
            for solver in solvers.drain(..) {
                let candidates = solver.real_space_exception_pairs(&system);
                if matches!(
                    restriction,
                    PairRestriction::IntraMolecular | PairRestriction::InterMolecular
                ) {
                    assert!(candidates.is_none());
                    continue;
                }
                let candidates = candidates.unwrap();
                assert!(candidates.iter().all(|&(i, j)| i < j && j < system.size()));
                assert!(candidates.windows(2).all(|p| p[0] < p[1]));
                let selected: Vec<_> = candidates
                    .into_iter()
                    .filter(|&(i, j)| solver.coulomb_scale(&system, i, j) != 1.0)
                    .collect();
                let mut dense = Vec::new();
                for i in 0..system.size() {
                    for j in (i + 1)..system.size() {
                        if solver.coulomb_scale(&system, i, j) != 1.0 {
                            dense.push((i, j));
                        }
                    }
                }
                assert_eq!(selected, dense, "{restriction:?}");
            }
        }
    }

    pub fn nacl_pair() -> System {
        let mut system = system_from_xyz(
            "2
        cell: 20.0
        Cl 0.0 0.0 0.0
        Na 1.5 0.0 0.0
        ",
        );
        system.particles_mut().charge[0] = -1.0;
        system.particles_mut().charge[1] = 1.0;
        return system;
    }

    pub fn water() -> System {
        let mut system = system_from_xyz(
            "3
        cell: 20.0
        O  0.0  0.0  0.0
        H -0.7 -0.7  0.3
        H  0.3 -0.3 -0.8
        ",
        );
        assert!(system.add_bond(0, 1).is_empty());
        assert!(system.add_bond(0, 2).is_empty());
        assert_eq!(system.molecules().count(), 1);

        for particle in system.particles_mut() {
            if particle.name == "O" {
                *particle.charge = -0.8476;
            } else if particle.name == "H" {
                *particle.charge = 0.4238;
            }
        }
        return system;
    }

    mod outside_exceptions {
        use super::*;
        use crate::{GlobalPotential, Molecule, Particle, UnitCell};
        use approx::assert_abs_diff_eq;

        fn pair(vector: [f64; 3]) -> System {
            let mut system = System::with_cell(UnitCell::cubic(40.0));
            let mut first = Particle::new("A");
            first.charge = 0.6;
            first.mass = 12.0;
            first.position = Vector3D::new(vector[0], vector[1], vector[2]);
            let mut second = Particle::new("B");
            second.charge = -0.4;
            second.mass = 12.0;
            system.add_molecule(Molecule::new(first));
            system.add_molecule(Molecule::new(second));
            system
        }

        fn solver(scale: f64) -> Ewald {
            let mut solver = Ewald::new(10.0, 12, 0.3);
            solver.set_coulomb_pair_scales(HashMap::from([((0, 1), scale)]));
            solver
        }

        fn analytic_cases() -> [([f64; 3], f64, f64, [f64; 3]); 4] {
            [
                (
                    [12.0, 2.0, -1.0],
                    0.0,
                    0.002_731_686_878_882_335,
                    [
                        0.000_220_000_264_168_396_23,
                        0.000_036_666_710_694_732_7,
                        -0.000_018_333_355_347_366_35,
                    ],
                ),
                (
                    [12.0, 2.0, -1.0],
                    0.4,
                    0.001_639_011_883_319_564_5,
                    [
                        0.000_131_999_593_384_817_4,
                        0.000_021_999_932_230_802_9,
                        -0.000_010_999_966_115_401_45,
                    ],
                ),
                (
                    [15.0, 1.0, 1.0],
                    0.0,
                    0.002_213_151_881_274_717_7,
                    [
                        0.000_146_243_515_383_723_74,
                        0.000_009_749_567_692_248_25,
                        0.000_009_749_567_692_248_25,
                    ],
                ),
                (
                    [15.0, 1.0, 1.0],
                    0.4,
                    0.001_327_891_128_620_060_2,
                    [
                        0.000_087_746_108_820_640_69,
                        0.000_005_849_740_588_042_712,
                        0.000_005_849_740_588_042_712,
                    ],
                ),
            ]
        }

        #[test]
        fn analytic_pair_energy_force_and_atomic_virial() {
            let cases = analytic_cases();
            for (vector, scale, expected_energy, expected_force) in cases {
                let mut system = pair(vector);
                let solver = solver(scale);
                let energy = solver.real_space_energy_direct(&system);
                assert_abs_diff_eq!(energy, expected_energy, epsilon = 1e-12);
                assert_abs_diff_eq!(
                    solver.real_space_energy_with_neighbor_list(&system),
                    energy,
                    epsilon = 1e-12
                );
                let mut direct = vec![Vector3D::zero(); 2];
                let mut neighbors = direct.clone();
                solver.real_space_forces_direct(&system, &mut direct);
                solver.real_space_forces_with_neighbor_list(&system, &mut neighbors);
                let virial = solver.real_space_atomic_virial_direct(&system);
                let neighbor_virial = solver.real_space_atomic_virial_with_neighbor_list(&system);
                let molecular = solver.real_space_molecular_virial(&system);
                for axis in 0..3 {
                    assert_abs_diff_eq!(direct[0][axis], expected_force[axis], epsilon = 1e-12);
                    assert_abs_diff_eq!(direct[0][axis], -direct[1][axis], epsilon = 1e-12);
                    assert_abs_diff_eq!(neighbors[0][axis], direct[0][axis], epsilon = 1e-12);
                    for other in 0..3 {
                        assert_abs_diff_eq!(
                            virial[axis][other],
                            direct[0][axis] * vector[other],
                            epsilon = 1e-10
                        );
                        assert_abs_diff_eq!(
                            neighbor_virial[axis][other],
                            virial[axis][other],
                            epsilon = 1e-12
                        );
                        assert_abs_diff_eq!(
                            molecular[axis][other],
                            virial[axis][other],
                            epsilon = 1e-10
                        );
                    }
                    let old = system.particles().position[0][axis];
                    let h = 1e-5;
                    system.particles_mut().position[0][axis] = old + h;
                    let plus = solver.real_space_energy_direct(&system);
                    system.particles_mut().position[0][axis] = old - h;
                    let minus = solver.real_space_energy_direct(&system);
                    system.particles_mut().position[0][axis] = old;
                    assert_abs_diff_eq!(
                        -(plus - minus) / (2.0 * h),
                        direct[0][axis],
                        epsilon = 1e-8
                    );
                    let strain = 1e-5;
                    system.particles_mut().position[0][axis] = old * (1.0 + strain);
                    let plus = solver.real_space_energy_direct(&system);
                    system.particles_mut().position[0][axis] = old * (1.0 - strain);
                    let minus = solver.real_space_energy_direct(&system);
                    system.particles_mut().position[0][axis] = old;
                    assert_abs_diff_eq!(
                        -(plus - minus) / (2.0 * strain),
                        virial[axis][axis],
                        epsilon = 1e-8
                    );
                }
                let mut moved = system.particles().position[0];
                moved[0] += 0.2;
                let delta = solver.real_space_move_molecule_cost(&system, 0, &[moved]);
                system.particles_mut().position[0] = moved;
                assert_abs_diff_eq!(
                    delta,
                    solver.real_space_energy_direct(&system) - energy,
                    epsilon = 1e-12
                );
            }
        }

        #[test]
        fn neighbor_candidates_cover_topology_scales_and_changes() {
            let mut system =
                system_from_xyz("5\ncell: 40.0\nA 0 0 0\nB 3 1 0\nC 7 1 1\nD 16 2 1\nE -17 1 0\n");
            for (i, charge) in [0.4, -0.3, 0.2, -0.5, 0.2].iter().enumerate() {
                system.particles_mut().charge[i] = *charge;
            }
            for (i, j) in [(0, 1), (1, 2), (2, 3)] {
                assert!(system.add_bond(i, j).is_empty());
            }
            for ring in [false, true] {
                if ring {
                    assert!(system.add_bond(0, 3).is_empty());
                }
                for restriction in [
                    PairRestriction::None,
                    PairRestriction::Exclude12,
                    PairRestriction::Exclude13,
                    PairRestriction::Exclude14,
                    PairRestriction::Scale14(0.4),
                    PairRestriction::InterMolecular,
                    PairRestriction::IntraMolecular,
                ] {
                    let mut ewald = Ewald::new(10.0, 12, 0.3);
                    ewald.set_restriction(restriction);
                    ewald.set_coulomb_pair_scales(HashMap::from([
                        ((0, 3), 0.3),
                        ((0, 4), 0.0),
                        ((1, 3), 0.0),
                    ]));
                    for x in [16.0, 12.0, 8.0, 16.0] {
                        system.particles_mut().position[3][0] = x;
                        assert_abs_diff_eq!(
                            ewald.real_space_energy_direct(&system),
                            ewald.real_space_energy_with_neighbor_list(&system),
                            epsilon = 1e-12
                        );
                        let mut a = vec![Vector3D::zero(); system.size()];
                        let mut b = a.clone();
                        ewald.real_space_forces_direct(&system, &mut a);
                        ewald.real_space_forces_with_neighbor_list(&system, &mut b);
                        let va = ewald.real_space_atomic_virial_direct(&system);
                        let vb = ewald.real_space_atomic_virial_with_neighbor_list(&system);
                        for i in 0..system.size() {
                            for axis in 0..3 {
                                assert_abs_diff_eq!(a[i][axis], b[i][axis], epsilon = 1e-12);
                            }
                        }
                        for i in 0..3 {
                            for j in 0..3 {
                                assert_abs_diff_eq!(va[i][j], vb[i][j], epsilon = 1e-12);
                            }
                        }
                    }
                }
            }
        }

        #[test]
        fn automatic_large_system_neighbor_path_keeps_outside_exceptions() {
            let mut system = System::with_cell(UnitCell::cubic(100.0));
            for i in 0..EWALD_CELL_LIST_THRESHOLD {
                let mut particle = Particle::new("Q");
                particle.charge = if i == 0 {
                    0.6
                } else if i == EWALD_CELL_LIST_THRESHOLD - 1 {
                    -0.4
                } else {
                    1e-100
                };
                particle.position = Vector3D::new(
                    (i % 20) as f64 * 4.0,
                    ((i / 20) % 10) as f64 * 4.0,
                    (i / 200) as f64 * 4.0,
                );
                system.add_molecule(Molecule::new(particle));
            }
            let mut ewald = Ewald::new(10.0, 12, 0.3);
            ewald.set_coulomb_pair_scales(HashMap::from([(
                (0, EWALD_CELL_LIST_THRESHOLD - 1),
                0.4,
            )]));
            assert!(Ewald::uses_neighbor_list(&system));
            let energy = ewald.real_space_energy(&system);
            assert!(ewald.neighbor_list_generation().is_some());
            assert_abs_diff_eq!(energy, ewald.real_space_energy_direct(&system), epsilon = 1e-12);
            let mut automatic = vec![Vector3D::zero(); system.size()];
            let mut direct = automatic.clone();
            ewald.real_space_forces(&system, &mut automatic);
            ewald.real_space_forces_direct(&system, &mut direct);
            let auto_virial = ewald.real_space_atomic_virial(&system);
            let direct_virial = ewald.real_space_atomic_virial_direct(&system);
            for i in 0..system.size() {
                for axis in 0..3 {
                    assert_abs_diff_eq!(automatic[i][axis], direct[i][axis], epsilon = 1e-12);
                }
            }
            for i in 0..3 {
                for j in 0..3 {
                    assert_abs_diff_eq!(auto_virial[i][j], direct_virial[i][j], epsilon = 1e-12);
                }
            }
        }

        fn check_total_correction(
            system: &mut System,
            reference: &dyn GlobalPotential,
            scaled: &dyn GlobalPotential,
            expected: &Ewald,
        ) {
            let expected_energy = expected.real_space_energy_direct(system);
            assert_abs_diff_eq!(
                scaled.energy(system) - reference.energy(system),
                expected_energy,
                epsilon = 1e-12
            );
            let mut a = vec![Vector3D::zero(); 2];
            let mut b = a.clone();
            let mut correction = a.clone();
            reference.forces(system, &mut a);
            scaled.forces(system, &mut b);
            expected.real_space_forces_direct(system, &mut correction);
            let vr = reference.atomic_virial(system);
            let vs = scaled.atomic_virial(system);
            let ve = expected.real_space_atomic_virial_direct(system);
            for axis in 0..3 {
                assert_abs_diff_eq!(b[0][axis] - a[0][axis], correction[0][axis], epsilon = 1e-12);
                for other in 0..3 {
                    assert_abs_diff_eq!(
                        vs[axis][other] - vr[axis][other],
                        ve[axis][other],
                        epsilon = 1e-10
                    );
                }
                let old = system.particles().position[0][axis];
                let h = 1e-5;
                system.particles_mut().position[0][axis] = old + h;
                let plus = scaled.energy(system) - reference.energy(system);
                system.particles_mut().position[0][axis] = old - h;
                let minus = scaled.energy(system) - reference.energy(system);
                system.particles_mut().position[0][axis] = old;
                assert_abs_diff_eq!(
                    -(plus - minus) / (2.0 * h),
                    correction[0][axis],
                    epsilon = 1e-8
                );
            }
        }

        #[test]
        fn full_ewald_includes_outside_exception() {
            let mut system = pair([15.0, 1.0, 1.0]);
            let normal = SharedEwald::new(Ewald::new(10.0, 12, 0.3));
            let scaled = SharedEwald::new(solver(0.4));
            check_total_correction(&mut system, &normal, &scaled, &solver(0.4));
        }

        #[test]
        fn scaled_pair_crossing_cutoff_remains_continuous() {
            let mut system = pair([10.0 - 1e-6, 0.0, 0.0]);
            let solver = solver(0.4);
            let inside = solver.real_space_energy_with_neighbor_list(&system);
            let mut inside_force = vec![Vector3D::zero(); 2];
            solver.real_space_forces_with_neighbor_list(&system, &mut inside_force);
            system.particles_mut().position[0][0] = 10.0 + 1e-6;
            let outside = solver.real_space_energy_with_neighbor_list(&system);
            let mut outside_force = vec![Vector3D::zero(); 2];
            solver.real_space_forces_with_neighbor_list(&system, &mut outside_force);
            assert_abs_diff_eq!(inside, outside, epsilon = 1e-8);
            assert_abs_diff_eq!(inside_force[0][0], outside_force[0][0], epsilon = 1e-8);
        }

        #[cfg(feature = "pme")]
        #[test]
        fn full_pme_includes_outside_exception() {
            use crate::{Pme, SharedPme};
            let mut system = pair([12.0, 2.0, -1.0]);
            let normal = SharedPme::new(Pme::new(10.0, 0.5, 6, Some(0.3)));
            let mut configured = Pme::new(10.0, 0.5, 6, Some(0.3));
            configured.set_coulomb_pair_scales(HashMap::from([((0, 1), 0.4)]));
            let scaled = SharedPme::new(configured);
            check_total_correction(&mut system, &normal, &scaled, &solver(0.4));
        }
    }

    #[test]
    fn with_accuracy() {
        let ewald = Ewald::with_accuracy(8.5, 1e-6, &water());
        assert!(f64::abs(ewald.alpha - 0.2998) < 1e-4);
        assert_eq!(ewald.kmax, 5);
    }

    mod errors {
        use super::*;
        use crate::GlobalPotential;
        use crate::UnitCell;

        #[test]
        #[should_panic(expected = "Ewald is not defined with infinite unit cell")]
        fn infinite_cell() {
            let mut system = nacl_pair();
            system.cell = UnitCell::infinite();
            let ewald = SharedEwald::new(Ewald::new(8.0, 10, None));
            let _ = ewald.energy(&system);
        }

        #[test]
        #[should_panic(expected = "the cutoff can not be negative in Ewald")]
        fn negative_cutoff() {
            let _ = Ewald::new(-8.0, 10, None);
        }

        #[test]
        #[should_panic(expected = "alpha can not be negative in Ewald")]
        fn negative_alpha() {
            let _ = Ewald::new(8.0, 10, -45.2);
        }

        #[test]
        #[should_panic(expected = "kmax can not be 0 in Ewald")]
        fn kmax_null() {
            let _ = Ewald::new(8.0, 0, None);
        }
    }

    mod pairs {
        use super::*;
        use crate::GlobalPotential;
        use approx::{assert_relative_eq, assert_ulps_eq};

        #[test]
        #[allow(clippy::unreadable_literal)]
        fn energy() {
            let system = nacl_pair();
            let ewald = SharedEwald::new(Ewald::new(8.0, 10, None));

            let energy = ewald.energy(&system);
            // This was computed by hand
            let energy_brute_force = -0.09262397663346732;
            assert_ulps_eq!(energy, energy_brute_force, epsilon = 1e-4);

            // Just checking that this does not crash
            let ewald = SharedEwald::new(Ewald::new(8.0, 1, None));
            let _ = ewald.energy(&system);
        }

        #[test]
        fn real_forces_finite_differences() {
            let mut system = nacl_pair();
            let mut ewald = Ewald::new(8.0, 10, None);
            ewald.prepare(&system.cell);

            let e = ewald.real_space_energy(&system);
            let eps = 1e-9;
            system.particles_mut().position[0][0] += eps;

            let e1 = ewald.real_space_energy(&system);
            let mut forces = vec![Vector3D::zero(); 2];
            ewald.real_space_forces(&system, &mut forces);
            assert_relative_eq!((e - e1) / eps, forces[0][0], epsilon = 1e-6);
        }

        #[test]
        fn scaled_pair_real_space_matches_analytic_and_force() {
            use std::collections::HashMap;
            use std::f64::consts::PI;

            let system = nacl_pair();
            let mut ewald = Ewald::new(8.0, 10, None);
            let scale = 1.0 / 1.2;
            let mut scales = HashMap::new();
            let _ = scales.insert((0, 1), scale);
            ewald.set_coulomb_pair_scales(scales);
            ewald.prepare(&system.cell);

            let r = 1.5;
            let qiqj = -1.0;
            let coulomb = qiqj / FOUR_PI_EPSILON_0;
            let alpha = PI / 8.0;
            let expected = coulomb * (scale - erf(alpha * r)) / r;
            assert_relative_eq!(ewald.real_space_energy(&system), expected, epsilon = 1e-12);

            let mut shifted = nacl_pair();
            let eps = 1e-8;
            shifted.particles_mut().position[0][0] += eps;
            let energy = ewald.real_space_energy(&system);
            let energy_shifted = ewald.real_space_energy(&shifted);
            let mut forces = vec![Vector3D::zero(); 2];
            ewald.real_space_forces(&system, &mut forces);
            // One-sided difference at the unshifted geometry.
            assert_relative_eq!((energy_shifted - energy) / eps, -forces[0][0], epsilon = 1e-5);
        }

        #[test]
        fn triclinic_real_space_energy_force_geometry() {
            use crate::UnitCell;

            let cell = UnitCell::triclinic(18.0, 16.0, 14.0, 75.0, 80.0, 85.0);
            let mut system = System::with_cell(cell);
            let positions = [
                Vector3D::new(1.0, 1.5, 2.0),
                Vector3D::new(4.0, 2.5, 3.0),
                Vector3D::new(7.0, 5.0, 4.0),
                Vector3D::new(10.0, 6.0, 5.0),
            ];
            let charges = [1.0, -1.0, 0.5, -0.5];
            for (pos, charge) in positions.iter().zip(charges.iter()) {
                let mut particle = crate::Particle::new("ion");
                particle.position = *pos;
                particle.charge = *charge;
                system.add_molecule(crate::Molecule::new(particle));
            }

            let mut ewald = Ewald::new(9.0, 8, None);
            ewald.prepare(&system.cell);

            let energy = ewald.real_space_energy(&system);
            let mut forces = vec![Vector3D::zero(); system.size()];
            ewald.real_space_forces(&system, &mut forces);

            let eps = 1e-8;
            for atom in 0..system.size() {
                for dim in 0..3 {
                    let mut perturbed = system.clone();
                    perturbed.particles_mut().position[atom][dim] += eps;
                    let e1 = ewald.real_space_energy(&perturbed);
                    let force_component = -(e1 - energy) / eps;
                    assert_relative_eq!(forces[atom][dim], force_component, epsilon = 1e-5);
                }
            }
        }

        #[test]
        fn k_space_forces_finite_differences() {
            let mut system = nacl_pair();
            // Using a small cutoff to increase the weight of k-space
            let mut ewald = Ewald::new(2.0, 10, None);
            ewald.prepare(&system.cell);

            let e = ewald.k_space_energy(&system);
            let eps = 1e-9;
            system.particles_mut().position[0][0] += eps;

            let e1 = ewald.k_space_energy(&system);
            let mut forces = vec![Vector3D::zero(); 2];
            ewald.k_space_forces(&system, &mut forces);
            assert_relative_eq!((e - e1) / eps, forces[0][0], epsilon = 1e-6);
        }

        #[test]
        fn total_forces() {
            let mut system = nacl_pair();
            let ewald = SharedEwald::new(Ewald::new(8.0, 10, None));

            let mut forces = vec![Vector3D::zero(); 2];
            ewald.forces(&system, &mut forces);
            let norm = (forces[0] + forces[1]).norm();
            // Total force should be null
            assert_ulps_eq!(norm, 0.0);

            // Force is attractive
            assert!(forces[0][0] > 0.0);
            assert!(forces[1][0] < 0.0);

            // Finite difference computation of the force
            let e = ewald.energy(&system);
            let eps = 1e-9;
            system.particles_mut().position[0][0] += eps;

            let e1 = ewald.energy(&system);
            let mut forces = vec![Vector3D::zero(); 2];
            ewald.forces(&system, &mut forces);
            assert_relative_eq!((e - e1) / eps, forces[0][0], epsilon = 1e-6);
        }
    }

    mod molecules {
        use super::*;
        use crate::Vector3D;
        use crate::{CoulombicPotential, GlobalPotential, PairRestriction};

        use approx::{assert_relative_eq, assert_ulps_eq};

        #[test]
        #[allow(clippy::unreadable_literal)]
        fn energy() {
            let system = water();
            let mut ewald = SharedEwald::new(Ewald::new(8.0, 10, None));
            ewald.set_restriction(PairRestriction::InterMolecular);

            let energy = ewald.energy(&system);
            let expected = -0.000009243868813825495;
            assert_ulps_eq!(energy, expected);
        }

        #[test]
        fn real_space_forces_finite_differences() {
            let mut system = water();
            let mut ewald = Ewald::new(8.0, 10, None);
            ewald.restriction = PairRestriction::InterMolecular;
            ewald.prepare(&system.cell);

            let mut forces = vec![Vector3D::zero(); 3];
            ewald.real_space_forces(&system, &mut forces);
            let force = forces[0][0];

            let eps = 1e-9;
            let e = ewald.real_space_energy(&system);
            system.particles_mut().position[0][0] += eps;
            let e1 = ewald.real_space_energy(&system);

            assert_relative_eq!((e - e1) / eps, force, epsilon = 1e-6);
        }

        #[test]
        fn k_space_forces_finite_differences() {
            let mut system = water();
            let mut ewald = Ewald::new(8.0, 10, None);
            ewald.restriction = PairRestriction::InterMolecular;
            ewald.prepare(&system.cell);

            let mut forces = vec![Vector3D::zero(); 3];
            ewald.k_space_forces(&system, &mut forces);
            let force = forces[0][0];

            let eps = 1e-9;
            let e = ewald.k_space_energy(&system);
            system.particles_mut().position[0][0] += eps;
            let e1 = ewald.k_space_energy(&system);

            assert_relative_eq!((e - e1) / eps, force, epsilon = 1e-6);
        }

        #[test]
        fn total_forces() {
            let mut system = water();
            let mut ewald = SharedEwald::new(Ewald::new(8.0, 10, None));
            ewald.set_restriction(PairRestriction::InterMolecular);

            let mut forces = vec![Vector3D::zero(); 3];
            ewald.forces(&system, &mut forces);
            let norm = (forces[0] + forces[1]).norm();
            // Total force should be null
            assert!(norm.abs() < 1e-3);

            let eps = 1e-9;
            let e = ewald.energy(&system);
            system.particles_mut().position[0][0] += eps;
            let e1 = ewald.energy(&system);

            let force = forces[0][0];
            assert_relative_eq!((e - e1) / eps, force, epsilon = 1e-6);
        }
    }

    mod atomic_virial {
        use super::*;
        use crate::Matrix3;
        use crate::PairRestriction;

        use approx::assert_relative_eq;

        fn scale(system: &mut System, i: usize, j: usize, eps: f64) {
            let mut scaling = Matrix3::one();
            scaling[i][j] += eps;
            let old_cell = system.cell;
            let new_cell = system.cell.scale(scaling);

            for position in system.particles_mut().position {
                *position = new_cell.cartesian(&old_cell.fractional(position));
            }
            system.cell = new_cell;
        }

        #[test]
        fn virial_is_energy() {
            // A nice property of Ewald summation for point charge systems
            let system = water();
            let ewald = SharedEwald::new(Ewald::new(8.0, 10, None));

            let energy = ewald.energy(&system);
            let virial = ewald.atomic_virial(&system).trace();
            assert_relative_eq!(energy, virial, max_relative = 1e-3);

            let system = nacl_pair();
            let ewald = SharedEwald::new(Ewald::new(8.0, 10, None));

            let energy = ewald.energy(&system);
            let virial = ewald.atomic_virial(&system).trace();
            assert_relative_eq!(energy, virial, max_relative = 1e-3);
        }

        #[test]
        fn real_space_finite_differences() {
            let mut system = water();
            let mut ewald = Ewald::new(8.0, 10, None);
            ewald.restriction = PairRestriction::InterMolecular;
            ewald.prepare(&system.cell);

            let eps = 1e-9;
            let virial = ewald.real_space_atomic_virial(&system);
            let mut finite_diff = Matrix3::zero();

            for i in 0..3 {
                for j in 0..3 {
                    ewald.prepare(&system.cell);
                    let e = ewald.real_space_energy(&system);
                    scale(&mut system, i, j, eps);
                    ewald.prepare(&system.cell);
                    let e1 = ewald.real_space_energy(&system);
                    finite_diff[i][j] = (e - e1) / eps;
                }
            }

            assert_relative_eq!(virial, finite_diff, epsilon = 1e-6);
        }

        #[test]
        fn k_space_finite_differences() {
            let mut system = water();
            let mut ewald = Ewald::new(2.0, 10, None);
            ewald.restriction = PairRestriction::InterMolecular;
            ewald.prepare(&system.cell);

            let eps = 1e-9;
            let virial = ewald.k_space_atomic_virial(&system);
            let mut finite_diff = Matrix3::zero();

            for i in 0..3 {
                for j in 0..3 {
                    ewald.prepare(&system.cell);
                    let e = ewald.k_space_energy(&system);
                    scale(&mut system, i, j, eps);
                    ewald.prepare(&system.cell);
                    let e1 = ewald.k_space_energy(&system);
                    finite_diff[i][j] = (e - e1) / eps;
                }
            }

            // Make sure the finite_diff matrix is symmetric
            finite_diff = (finite_diff + finite_diff.transposed()) / 2.0;
            assert_relative_eq!(virial, finite_diff, epsilon = 1e-6);
        }
    }

    use approx::assert_relative_eq;

    #[test]
    #[allow(clippy::items_after_statements)]
    fn move_molecule() {
        let mut system = system_from_xyz(
            "6
        cell: 20.0
        H  0.3 -0.3 -0.8
        O  0.0  0.0  0.0
        H -0.7 -0.7  0.3
        H  2.3  1.7 -0.8
        O  2.0  2.0  0.0
        H  1.3  1.3  0.3
        ",
        );
        assert!(system.add_bond(0, 1).is_empty());
        assert!(system.add_bond(1, 2).is_empty());
        assert!(system.add_bond(3, 4).is_empty());
        assert!(system.add_bond(4, 5).is_empty());
        assert_eq!(system.molecules().count(), 2);

        for particle in system.particles_mut() {
            if particle.name == "O" {
                *particle.charge = -0.8476;
            } else if particle.name == "H" {
                *particle.charge = 0.4238;
            }
        }

        type CostCompute = fn(
            ewald: &SharedEwald,
            system: &System,
            molecule: usize,
            positions: &[Vector3D],
        ) -> f64;
        type EnergyCompute = fn(ewald: &SharedEwald, system: &System) -> f64;

        #[allow(clippy::unreadable_literal)]
        let check_cache = |mut system: System,
                           ewald: Ewald,
                           compute_energy: EnergyCompute,
                           compute_cost: CostCompute| {
            let mut ewald = SharedEwald::new(ewald);
            ewald.set_restriction(PairRestriction::InterMolecular);
            ewald.write().prepare(&system.cell);

            let check = ewald.clone();
            // Initialize cached values
            let _ = compute_energy(&ewald, &system);
            let old_energy = compute_energy(&check, &system);

            let new_positions = &[
                Vector3D::new(0.41727, 2.29401, -0.0558),
                Vector3D::new(0.5097743599026461, 3.194114034722624, -0.020364564697826326),
                Vector3D::new(-0.2501317777731211, 3.562366060753896, -0.6178033542374419),
            ];
            let cost = compute_cost(&ewald, &system, 0, new_positions);

            system.particles_mut().position[0] = new_positions[0];
            system.particles_mut().position[1] = new_positions[1];
            system.particles_mut().position[2] = new_positions[2];
            let new_energy = compute_energy(&check, &system);
            assert_relative_eq!(cost, new_energy - old_energy, max_relative = 1e-12);
        };

        // Real space energy
        check_cache(
            system.clone(),
            Ewald::new(8.0, 10, None),
            |ewald, system| ewald.read().real_space_energy(system),
            |ewald, system, molecule, positions| {
                ewald.read().real_space_move_molecule_cost(system, molecule, positions)
            },
        );

        // k-space energy
        check_cache(
            system.clone(),
            Ewald::new(2.0, 10, None),
            |ewald, system| ewald.write().k_space_energy(system),
            |ewald, system, molecule, positions| {
                ewald.write().k_space_move_molecule_cost(system, molecule, positions)
            },
        );

        // Whole energy at once
        check_cache(
            system,
            Ewald::new(8.0, 10, None),
            |ewald, system| ewald.energy(system),
            |ewald, system, molecule, positions| {
                ewald.move_molecule_cost(system, molecule, positions)
            },
        );
    }

    // Comparing the value for each component of Ewald energy with the NIST
    // reference. See `tests/nist-spce.rs` for more information. These tests
    // check values that are not accessible from the outside of gumol-core.
    mod nist {
        #![allow(clippy::unreadable_literal)]
        use super::*;

        use std::fs::File;
        use std::io::Read;
        use std::path::Path;

        pub fn get_system(path: &str) -> System {
            let path = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("..")
                .join("tests")
                .join("data")
                .join("nist-spce")
                .join(path);

            let mut file = File::open(path).unwrap();
            let mut buffer = String::new();
            let _ = file.read_to_string(&mut buffer).unwrap();

            let mut system = system_from_xyz(&buffer);

            for i in 0..system.size() {
                if i % 3 == 0 {
                    let _ = system.add_bond(i, i + 1);
                    let _ = system.add_bond(i, i + 2);
                }
            }

            for particle in system.particles_mut() {
                match particle.name.as_ref() {
                    "H" => *particle.charge = 0.42380,
                    "O" => *particle.charge = -2.0 * 0.42380,
                    other => panic!("Unknown particle name: {other}"),
                }
            }

            return system;
        }

        #[test]
        fn cells() {
            let system = get_system("spce-1.xyz");
            assert_eq!(system.cell.a(), 20.0);
            assert_eq!(system.cell.b(), 20.0);
            assert_eq!(system.cell.c(), 20.0);

            let system = get_system("spce-2.xyz");
            assert_eq!(system.cell.a(), 20.0);
            assert_eq!(system.cell.b(), 20.0);
            assert_eq!(system.cell.c(), 20.0);

            let system = get_system("spce-3.xyz");
            assert_eq!(system.cell.a(), 20.0);
            assert_eq!(system.cell.b(), 20.0);
            assert_eq!(system.cell.c(), 20.0);

            let system = get_system("spce-4.xyz");
            assert_eq!(system.cell.a(), 30.0);
            assert_eq!(system.cell.b(), 30.0);
            assert_eq!(system.cell.c(), 30.0);
        }

        #[test]
        fn with_accuracy() {
            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-1.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2826) < 1e-4);
            assert_eq!(ewald.kmax, 5);

            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-2.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2900) < 1e-4);
            assert_eq!(ewald.kmax, 5);

            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-3.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2943) < 1e-4);
            assert_eq!(ewald.kmax, 5);

            let ewald = Ewald::with_accuracy(9.0, 1e-5, &get_system("spce-4.xyz"));
            assert!(f64::abs(ewald.alpha - 0.2912) < 1e-4);
            assert_eq!(ewald.kmax, 8);
        }

        #[allow(clippy::unreadable_literal)]
        mod cutoff_9 {
            use super::*;
            use crate::consts::K_BOLTZMANN;
            use crate::units;
            const CUTOFF: f64 = 9.0;

            #[test]
            fn nist1() {
                let system = get_system("spce-1.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 2.251086e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 6.27009e3;
                assert_relative_eq!(energy, expected, max_relative = 2e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -2.84469e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist1_virial() {
                let system = get_system("spce-1.xyz");
                let mut ewald = Ewald::new(CUTOFF, 8, 0.364209);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-3852.8846, 264.92131, 15.263331],
                        [264.92131, -3778.4993, -108.79484],
                        [15.263331, -108.79484, -1885.924],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-124.54878, 5.3873858, 15.093282],
                        [5.3873858, -111.92329, -36.333371],
                        [15.093282, -36.333371, -248.12515],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }

            #[test]
            fn nist2() {
                let system = get_system("spce-2.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 4.4269e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 6.03495e3;
                assert_relative_eq!(energy, expected, max_relative = 5e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -5.68938e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist2_virial() {
                let system = get_system("spce-2.xyz");
                let mut ewald = Ewald::new(CUTOFF, 8, 0.370036);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-6388.8957, -158.39688, -344.71965],
                        [-158.39688, -6988.116, 443.24826],
                        [-344.71965, 443.24826, -7169.9086],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-296.86013, -10.296217, -3.0451399],
                        [-10.296217, -250.90827, -7.9310376],
                        [-3.0451399, -7.9310376, -299.97078],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }

            #[test]
            fn nist3() {
                let system = get_system("spce-3.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 6.46678e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 5.24461e3;
                assert_relative_eq!(energy, expected, max_relative = 2e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -8.53407e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist3_virial() {
                let system = get_system("spce-3.xyz");
                let mut ewald = Ewald::new(CUTOFF, 8, 0.373403);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-10038.765, -1366.2912, 95.727168],
                        [-1366.2912, -12683.884, -213.42417],
                        [95.727168, -213.42417, -11624.416],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-255.20669, 18.680095, -37.1178],
                        [18.680095, -275.89451, -5.1062841],
                        [-37.1178, -5.1062841, -232.9918],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }

            #[test]
            fn nist4() {
                let system = get_system("spce-4.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 1.07011e7;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 7.58785e3;
                assert_relative_eq!(energy, expected, max_relative = 2e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -1.42235e7;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist4_virial() {
                let system = get_system("spce-4.xyz");
                let mut ewald = Ewald::new(CUTOFF, 12, 0.370914);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-5586.0358, -136.58999, -30.075826],
                        [-136.58999, -5846.9018, -121.54568],
                        [-30.075826, -121.54568, -4988.8238],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 5e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-482.8217, -17.877365, 11.908942],
                        [-17.877365, -465.33957, 3.5274012],
                        [11.908942, 3.5274012, -536.23714],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }
        }

        #[allow(clippy::unreadable_literal)]
        mod cutoff_10 {
            use super::*;
            use crate::consts::K_BOLTZMANN;
            use crate::units;
            const CUTOFF: f64 = 10.0;

            #[test]
            fn nist1() {
                let system = get_system("spce-1.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 2.251101e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 6.27009e3;
                assert_relative_eq!(energy, expected, max_relative = 2e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -2.84469e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist1_virial() {
                let system = get_system("spce-1.xyz");
                let mut ewald = Ewald::new(CUTOFF, 7, 0.326983);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-3916.4836, 268.02381, 23.686442],
                        [268.02381, -3839.2663, -118.84454],
                        [23.686442, -118.84454, -1945.1106],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-61.298853, 2.0228732, 6.70617],
                        [2.0228732, -51.134442, -26.2246],
                        [6.70617, -26.2246, -188.90856],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }

            #[test]
            fn nist2() {
                let system = get_system("spce-2.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 4.42703e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 6.03495e3;
                assert_relative_eq!(energy, expected, max_relative = 5e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -5.68938e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist2_virial() {
                let system = get_system("spce-2.xyz");
                let mut ewald = Ewald::new(CUTOFF, 8, 0.332241);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-6515.4904, -161.25038, -340.79656],
                        [-161.25038, -7099.813, 440.80231],
                        [-340.79656, 440.80231, -7285.3392],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-171.16013, -7.5200295, -6.7910143],
                        [-7.5200295, -140.58412, -5.5476543],
                        [-6.7910143, -5.5476543, -185.27155],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }

            #[test]
            fn nist3() {
                let system = get_system("spce-3.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 6.46701e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 5.24461e3;
                assert_relative_eq!(energy, expected, max_relative = 2e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -8.53407e6;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist3_virial() {
                let system = get_system("spce-3.xyz");
                let mut ewald = Ewald::new(CUTOFF, 8, 0.335278);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-10159.552, -1365.6921, 85.837259],
                        [-1365.6921, -12806.406, -202.68293],
                        [85.837259, -202.68293, -11744.811],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-136.28835, 18.49649, -27.386553],
                        [18.49649, -155.56804, -15.667645],
                        [-27.386553, -15.667645, -114.48139],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }

            #[test]
            fn nist4() {
                let system = get_system("spce-4.xyz");

                let alpha = 5.6 / system.cell.a();
                let mut ewald = Ewald::new(CUTOFF, 5, alpha);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let energy = ewald.real_space_energy(&system) / K_BOLTZMANN;
                let expected = 1.057604e7;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);

                let energy = ewald.k_space_energy(&system) / K_BOLTZMANN;
                let expected = 7.58785e3;
                assert_relative_eq!(energy, expected, max_relative = 2e-3);

                let energy = ewald.self_energy(&system) / K_BOLTZMANN;
                let expected = -1.42235e7;
                assert_relative_eq!(energy, expected, max_relative = 1e-4);
            }

            #[test]
            fn nist4_virial() {
                let system = get_system("spce-4.xyz");
                let mut ewald = Ewald::new(CUTOFF, 11, 0.333033);
                ewald.restriction = PairRestriction::InterMolecular;
                ewald.prepare(&system.cell);

                let convert = units::from(1.0, "atm").unwrap() * system.volume();

                let virial = ewald.real_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-5782.9498, -144.67187, -31.932323],
                        [-144.67187, -6052.8821, -121.95614],
                        [-31.932323, -121.95614, -5205.1646],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let virial = ewald.k_space_atomic_virial(&system);
                let expected = convert
                    * Matrix3::new([
                        [-288.2612, -9.676199, 13.775332],
                        [-9.676199, -261.38081, 3.8066323],
                        [13.775332, 3.8066323, -322.02403],
                    ]);
                assert_relative_eq!(virial, expected, max_relative = 1e-3);

                let ewald = SharedEwald::new(ewald);
                let energy = ewald.energy(&system);
                let virial = ewald.atomic_virial(&system).trace();
                assert_relative_eq!(energy, virial, max_relative = 1e-3);
            }
        }
    }
}
