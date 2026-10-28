// Gumol — BSD-3-Clause
//! Exact nearest-reference-site search for orthorhombic and infinite cells.

use gumol_core::{CellShape, UnitCell, Vector3D};

struct Node {
    site: usize,
    point: Vector3D,
    low: Vector3D,
    high: Vector3D,
    children: [Option<Box<Node>>; 2],
}

pub(super) struct SiteIndex {
    root: Option<Box<Node>>,
    lengths: Option<Vector3D>,
}

impl SiteIndex {
    pub(super) fn new(sites: &[Vector3D], cell: &UnitCell) -> Option<Self> {
        if cell.shape() == CellShape::Triclinic {
            return None;
        }
        let lengths = (!cell.is_infinite()).then(|| cell.lengths());
        let mut points: Vec<_> =
            sites.iter().enumerate().map(|(i, &p)| (i, Self::wrap(p, lengths))).collect();
        Some(Self {
            root: Node::build(&mut points, 0),
            lengths,
        })
    }

    fn wrap(mut point: Vector3D, lengths: Option<Vector3D>) -> Vector3D {
        if let Some(lengths) = lengths {
            for axis in 0..3 {
                point[axis] = point[axis].rem_euclid(lengths[axis]);
            }
        }
        point
    }

    pub(super) fn nearest(&self, point: Vector3D) -> (usize, f64) {
        let point = Self::wrap(point, self.lengths);
        let mut best = (usize::MAX, f64::INFINITY);
        if let Some(node) = &self.root {
            node.search(point, self.lengths, &mut best);
        }
        (best.0, best.1.sqrt())
    }

    /// Return sites in their original order, preserving weighted sampling order.
    pub(super) fn within_radius(&self, point: Vector3D, radius: f64) -> Vec<usize> {
        let point = Self::wrap(point, self.lengths);
        let mut found = Vec::new();
        if let Some(root) = &self.root {
            root.collect_within(point, self.lengths, radius * radius, &mut found);
        }
        found.sort_unstable();
        found
    }
}

impl Node {
    fn collect_within(
        &self,
        point: Vector3D,
        lengths: Option<Vector3D>,
        radius2: f64,
        found: &mut Vec<usize>,
    ) {
        let mut delta = point - self.point;
        if let Some(lengths) = lengths {
            for axis in 0..3 {
                delta[axis] -= (delta[axis] / lengths[axis]).round() * lengths[axis];
            }
        }
        if delta.norm2() <= radius2 {
            found.push(self.site);
        }
        for child in self.children.iter().flatten() {
            if child.lower_bound(point, lengths) <= radius2 + 32.0 * f64::EPSILON * radius2.max(1.0)
            {
                child.collect_within(point, lengths, radius2, found);
            }
        }
    }
    fn build(points: &mut [(usize, Vector3D)], depth: usize) -> Option<Box<Self>> {
        if points.is_empty() {
            return None;
        }
        let axis = depth % 3;
        let middle = points.len() / 2;
        let _ = points.select_nth_unstable_by(middle, |a, b| {
            a.1[axis].total_cmp(&b.1[axis]).then(a.0.cmp(&b.0))
        });
        let (site, point) = points[middle];
        let (left, right) = points.split_at_mut(middle);
        let children = [
            Self::build(left, depth + 1),
            Self::build(&mut right[1..], depth + 1),
        ];
        let mut low = point;
        let mut high = point;
        for child in children.iter().flatten() {
            for axis in 0..3 {
                low[axis] = low[axis].min(child.low[axis]);
                high[axis] = high[axis].max(child.high[axis]);
            }
        }
        Some(Box::new(Self {
            site,
            point,
            low,
            high,
            children,
        }))
    }

    fn lower_bound(&self, point: Vector3D, lengths: Option<Vector3D>) -> f64 {
        (0..3)
            .map(|axis| {
                let distance = |x: f64| (self.low[axis] - x).max(x - self.high[axis]).max(0.0);
                let mut d = distance(point[axis]);
                if let Some(lengths) = lengths {
                    d = d
                        .min(distance(point[axis] - lengths[axis]))
                        .min(distance(point[axis] + lengths[axis]));
                }
                d * d
            })
            .sum()
    }

    fn search(&self, point: Vector3D, lengths: Option<Vector3D>, best: &mut (usize, f64)) {
        let mut delta = point - self.point;
        if let Some(lengths) = lengths {
            for axis in 0..3 {
                delta[axis] -= (delta[axis] / lengths[axis]).round() * lengths[axis];
            }
        }
        let d2 = delta.norm2();
        if d2 < best.1 || (d2 == best.1 && self.site < best.0) {
            *best = (self.site, d2);
        }
        let bounds = self
            .children
            .each_ref()
            .map(|child| child.as_ref().map_or(f64::INFINITY, |c| c.lower_bound(point, lengths)));
        let order = if bounds[0] <= bounds[1] {
            [0, 1]
        } else {
            [1, 0]
        };
        for child in order {
            // Include ties and a small rounding margin in pruning. Exact
            // site-index tie breaking matches the reference's ascending scan.
            if bounds[child] <= best.1 + 32.0 * f64::EPSILON * best.1.max(1.0) {
                if let Some(node) = &self.children[child] {
                    node.search(point, lengths, best);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn periodic_and_unbounded_search_match_exhaustive_reference() {
        let sites: Vec<_> = (0..257)
            .map(|i| {
                Vector3D::new(
                    (i * 17 % 101) as f64 / 5.0,
                    (i * 29 % 113) as f64 / 7.0,
                    (i * 43 % 127) as f64 / 9.0,
                )
            })
            .collect();
        for cell in [UnitCell::ortho(23.0, 19.0, 17.0), UnitCell::infinite()] {
            let tree = SiteIndex::new(&sites, &cell).unwrap();
            for i in 0..173 {
                let p =
                    Vector3D::new(i as f64 * 0.73 - 42.0, i as f64 * 0.31 - 23.0, i as f64 * 0.17);
                let expected = sites
                    .iter()
                    .enumerate()
                    .map(|(j, &q)| {
                        let mut d = p - q;
                        cell.vector_image(&mut d);
                        (j, d.norm2())
                    })
                    .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
                    .unwrap();
                let actual = tree.nearest(p);
                assert_eq!(actual.0, expected.0);
                assert!((actual.1 - expected.1.sqrt()).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn equal_distances_choose_the_first_reference_site() {
        let cell = UnitCell::cubic(10.0);
        let sites = [Vector3D::new(9.0, 0.0, 0.0), Vector3D::new(1.0, 0.0, 0.0)];
        assert_eq!(SiteIndex::new(&sites, &cell).unwrap().nearest(Vector3D::zero()), (0, 1.0));
    }

    #[test]
    fn radius_queries_match_exhaustive_search_in_original_order() {
        let sites: Vec<_> = (0..257)
            .map(|i| {
                Vector3D::new(
                    (i * 17 % 101) as f64 / 5.0,
                    (i * 29 % 113) as f64 / 7.0,
                    (i * 43 % 127) as f64 / 9.0,
                )
            })
            .collect();
        for cell in [UnitCell::infinite(), UnitCell::ortho(23.0, 19.0, 17.0)] {
            let tree = SiteIndex::new(&sites, &cell).unwrap();
            for i in 0..100 {
                let point = Vector3D::new(i as f64 * 0.73 - 20.0, i as f64 * 0.31, i as f64 * 0.17);
                for radius in [0.0, 1.0, 3.0, 20.0] {
                    let expected: Vec<_> = sites
                        .iter()
                        .enumerate()
                        .filter_map(|(j, &site)| {
                            let mut delta = point - site;
                            cell.vector_image(&mut delta);
                            (delta.norm2() <= radius * radius).then_some(j)
                        })
                        .collect();
                    assert_eq!(tree.within_radius(point, radius), expected);
                }
            }
        }
        let sites = [Vector3D::new(1.0, 0.0, 0.0), Vector3D::new(-1.0, 0.0, 0.0)];
        assert_eq!(
            SiteIndex::new(&sites, &UnitCell::infinite())
                .unwrap()
                .within_radius(Vector3D::zero(), 1.0),
            vec![0, 1]
        );
    }
}
