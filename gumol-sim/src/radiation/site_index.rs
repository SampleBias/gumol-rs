// Gumol — BSD-3-Clause
//! Exact nearest-reference-site search for periodic and infinite cells.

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

/// Fractional-coordinate tree with conservative Cartesian distance bounds.
pub(super) struct TriclinicSiteIndex<'a> {
    root: Option<Box<Node>>,
    sites: &'a [Vector3D],
    cell: UnitCell,
    heights: Vector3D,
    margin: f64,
}

impl<'a> TriclinicSiteIndex<'a> {
    pub(super) fn new(sites: &'a [Vector3D], cell: &UnitCell) -> Option<Self> {
        let heights = cell.lengths();
        if (0..3).any(|i| !heights[i].is_finite() || heights[i] <= 0.0) {
            return None;
        }
        let mut scale = 1.0_f64;
        let mut points = Vec::with_capacity(sites.len());
        for (i, site) in sites.iter().enumerate() {
            let fractional = cell.fractional(site);
            if (0..3).any(|axis| !fractional[axis].is_finite() || fractional[axis].abs() > 10_000.0)
            {
                return None;
            }
            for axis in 0..3 {
                scale = scale.max(site[axis].abs());
            }
            points.push((i, SiteIndex::wrap(fractional, Some(Vector3D::new(1.0, 1.0, 1.0)))));
        }
        Some(Self {
            root: Node::build(&mut points, 0),
            sites,
            cell: *cell,
            heights,
            margin: 1e-10 * scale.max(cell.a()).max(cell.b()).max(cell.c()),
        })
    }

    /// Returns None for coordinates too large for a reliable wrapped bound.
    pub(super) fn nearest(&self, point: Vector3D) -> Option<(usize, f64)> {
        let fractional = self.cell.fractional(&point);
        if (0..3).any(|axis| !fractional[axis].is_finite() || fractional[axis].abs() > 10_000.0) {
            return None;
        }
        let wrapped = SiteIndex::wrap(fractional, Some(Vector3D::new(1.0, 1.0, 1.0)));
        let margin = self.margin.max(1e-10 * point.norm());
        let mut best = (usize::MAX, f64::INFINITY);
        if let Some(root) = &self.root {
            self.search(root, point, wrapped, margin, &mut best);
        }
        Some((best.0, best.1.sqrt()))
    }

    fn search(
        &self,
        node: &Node,
        point: Vector3D,
        wrapped: Vector3D,
        margin: f64,
        best: &mut (usize, f64),
    ) {
        let mut delta = point - self.sites[node.site];
        self.cell.vector_image(&mut delta);
        let d2 = delta.norm2();
        if d2 < best.1
            || (d2.partial_cmp(&best.1) == Some(std::cmp::Ordering::Equal) && node.site < best.0)
        {
            *best = (node.site, d2);
        }
        let bounds = node.children.each_ref().map(|child| {
            child
                .as_ref()
                .map_or(f64::INFINITY, |c| c.triclinic_bound(wrapped, self.heights, margin))
        });
        let order = if bounds[0] <= bounds[1] {
            [0, 1]
        } else {
            [1, 0]
        };
        for child in order {
            if bounds[child] <= best.1 {
                if let Some(node) = &node.children[child] {
                    self.search(node, point, wrapped, margin, best);
                }
            }
        }
    }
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
    fn triclinic_bound(&self, point: Vector3D, heights: Vector3D, margin: f64) -> f64 {
        // Each fractional component measures distance between parallel cell
        // faces. Its physical distance is a lower bound on the vector norm.
        (0..3)
            .map(|axis| {
                let distance = |x: f64| (self.low[axis] - x).max(x - self.high[axis]).max(0.0);
                let d = distance(point[axis])
                    .min(distance(point[axis] - 1.0))
                    .min(distance(point[axis] + 1.0));
                (d * heights[axis] - margin).max(0.0).powi(2)
            })
            .fold(0.0, f64::max)
    }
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
        if d2 < best.1
            || (d2.partial_cmp(&best.1) == Some(std::cmp::Ordering::Equal) && self.site < best.0)
        {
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
    fn triclinic_nearest_matches_exhaustive_with_skew_and_periodic_images() {
        for cell in [
            UnitCell::triclinic(23.0, 19.0, 17.0, 75.0, 80.0, 70.0),
            UnitCell::triclinic(40.0, 4.0, 18.0, 90.0, 85.0, 35.0),
            UnitCell::triclinic(10.0, 10.0, 10.0, 60.0, 60.0, 30.0),
        ] {
            let sites: Vec<_> = (0..257)
                .map(|i| {
                    cell.cartesian(&Vector3D::new(
                        f64::from(i * 17 % 101) / 31.0 - 1.0,
                        f64::from(i * 29 % 113) / 37.0 - 1.0,
                        f64::from(i * 43 % 127) / 41.0 - 1.0,
                    ))
                })
                .collect();
            let index = TriclinicSiteIndex::new(&sites, &cell).unwrap();
            for i in 0..400 {
                let point = cell.cartesian(&Vector3D::new(
                    f64::from(i * 19 % 151) / 29.0 - 2.0,
                    f64::from(i * 31 % 157) / 33.0 - 2.0,
                    f64::from(i * 47 % 163) / 39.0 - 2.0,
                ));
                let expected = sites
                    .iter()
                    .enumerate()
                    .map(|(j, &site)| {
                        let mut d = point - site;
                        cell.vector_image(&mut d);
                        (j, d.norm2())
                    })
                    .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
                    .unwrap();
                let actual = index.nearest(point).unwrap();
                assert_eq!(actual.0, expected.0, "cell {cell:?}, query {i}");
                assert_eq!(actual.1, expected.1.sqrt());
            }
            assert!(index.nearest(cell.cartesian(&Vector3D::new(20_000.0, 0.0, 0.0))).is_none());
        }
    }

    #[test]
    fn triclinic_ties_choose_first_site() {
        let cell = UnitCell::triclinic(10.0, 12.0, 15.0, 70.0, 80.0, 65.0);
        let sites = [Vector3D::new(1.0, 0.0, 0.0), Vector3D::new(1.0, 0.0, 0.0)];
        assert_eq!(
            TriclinicSiteIndex::new(&sites, &cell).unwrap().nearest(Vector3D::zero()),
            Some((0, 1.0))
        );
    }

    #[test]
    fn periodic_and_unbounded_search_match_exhaustive_reference() {
        let sites: Vec<_> = (0..257)
            .map(|i| {
                Vector3D::new(
                    f64::from(i * 17 % 101) / 5.0,
                    f64::from(i * 29 % 113) / 7.0,
                    f64::from(i * 43 % 127) / 9.0,
                )
            })
            .collect();
        for cell in [UnitCell::ortho(23.0, 19.0, 17.0), UnitCell::infinite()] {
            let tree = SiteIndex::new(&sites, &cell).unwrap();
            for i in 0..173 {
                let p = Vector3D::new(
                    f64::from(i) * 0.73 - 42.0,
                    f64::from(i) * 0.31 - 23.0,
                    f64::from(i) * 0.17,
                );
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
                    f64::from(i * 17 % 101) / 5.0,
                    f64::from(i * 29 % 113) / 7.0,
                    f64::from(i * 43 % 127) / 9.0,
                )
            })
            .collect();
        for cell in [UnitCell::infinite(), UnitCell::ortho(23.0, 19.0, 17.0)] {
            let tree = SiteIndex::new(&sites, &cell).unwrap();
            for i in 0..100 {
                let point = Vector3D::new(
                    f64::from(i) * 0.73 - 20.0,
                    f64::from(i) * 0.31,
                    f64::from(i) * 0.17,
                );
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
