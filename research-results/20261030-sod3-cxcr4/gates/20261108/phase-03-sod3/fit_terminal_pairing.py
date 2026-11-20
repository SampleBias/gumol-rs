"""Fit candidate Cys219 pairs with rigid backbone and side-chain torsion rotations."""
import argparse
import sys
import math
from build_intact_panel import PANEL
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from numba import njit
from build_common_core import xyz
from audit_sequence_panel import read_pinned

@njit
def rotate(x0, angles, axes, groups, offsets):
    x = x0.copy()
    for k in range(len(angles)):
        a, b = axes[k]
        org = x[a].copy()
        u = x[b] - org
        u /= np.sqrt(np.dot(u, u))
        c, s = (np.cos(angles[k]), np.sin(angles[k]))
        for j in groups[offsets[k]:offsets[k + 1]]:
            v = x[j] - org
            x[j] = org + c * v + (1 - c) * u * np.dot(u, v) + s * np.cross(u, v)
    return x

@njit
def angular_gradient(x, g, axes, groups, offsets):
    result = np.zeros(len(axes))
    for k in range(len(axes)):
        a, b = axes[k]
        u = x[b] - x[a]
        u /= np.sqrt(np.dot(u, u))
        for j in groups[offsets[k]:offsets[k + 1]]:
            result[k] += np.dot(g[j], np.cross(u, x[j] - x[a]))
    return result

class Fit:
    """Fit only residues 206–222 while holding the rest of the protein and crystal environment fixed."""

    def __init__(self, pdb, pairs):
        self.lines = pdb.splitlines()
        self.lines.insert(4, f"REMARK 950 CYS219 GEOMETRY RESTRAINED TO {pairs[:2]} AND {pairs[2:]}.")
        self.lines_by_atom = []
        atoms = []
        fixed = []
        self.fixed_ids = []
        for i, line in enumerate(self.lines):
            if not line.startswith('ATOM  '):
                continue
            key = (line[21], int(line[22:26]), line[12:16].strip())
            if key[1] >= 206:
                self.lines_by_atom.append(i)
                atoms.append(key)
            else:
                self.fixed_ids.append(key)
                fixed.append(xyz(line))
        for line in read_pinned('2jlp.pdb').splitlines():
            if line.startswith('HETATM'):
                self.fixed_ids.append(('het', int(line[22:26]), line[12:16].strip()))
                fixed.append(xyz(line))
        self.x0 = np.array([xyz(self.lines[i]) for i in self.lines_by_atom])
        self.fixed = np.array(fixed)
        self.fixed_tree = cKDTree(self.fixed)
        lookup = {key: i for i, key in enumerate(atoms)}
        axes = []
        groups = []
        offsets = [0]
        for chain in 'ABCD':
            for i in range(206, 223):
                this = {name: j for j, (c, p, name) in enumerate(atoms) if c == chain and p == i}
                after = [j for j, (c, p, _) in enumerate(atoms) if c == chain and p > i]
                torsions = [(this['N'], this['CA'], [j for a, j in this.items() if a not in ('N', 'CA')] + after)]
                if i < 222:
                    torsions.append((this['CA'], this['C'], [this['O'], *after]))
                if i == 219:
                    torsions.append((this['CA'], this['CB'], [this['SG']]))
                for a, b, g in torsions:
                    axes.append((a, b))
                    groups.extend(g)
                    offsets.append(len(groups))
        self.axes = np.array(axes)
        self.groups = np.array(groups)
        self.offsets = np.array(offsets)
        # Convert the S–S length, two C–S–S angles and absolute torsion to four distances.
        self.targets = []
        self.can_repulse = np.ones((len(atoms), len(atoms)), dtype=bool)
        for i, (ch, p, name) in enumerate(atoms):
            for j in range(i):
                c, q, a = atoms[j]
                if ch == c and (p == q or (q == p - 1 and a == 'C' and name == 'N')):
                    self.can_repulse[i, j] = self.can_repulse[j, i] = False
        self.exceptions = {(j, self.fixed_ids.index((ch, 205, 'C'))) for j, (ch, p, a) in enumerate(atoms) if p == 206 and a == 'N'}
        for c, d in (pairs[:2], pairs[2:]):
            a, b, f, g = (lookup[c, 219, 'CB'], lookup[c, 219, 'SG'], lookup[d, 219, 'SG'], lookup[d, 219, 'CB'])
            l1, l2 = (math.dist(self.x0[a], self.x0[b]), math.dist(self.x0[f], self.x0[g]))
            h = 2.03
            u = math.cos(math.radians(104.0))
            v = math.sqrt(1 - u * u)
            cb1_s2 = math.sqrt(l1*l1 + h*h - 2*l1*h*u)
            s1_cb2 = math.sqrt(l2*l2 + h*h - 2*l2*h*u)
            cb1_cb2 = math.sqrt((h-u*(l1+l2))**2 + (l1*v)**2 + (l2*v)**2)
            self.targets.extend([(b, f, h, 32.0), (a, f, cb1_s2, 10.0),
                                 (b, g, s1_cb2, 10.0), (a, g, cb1_cb2, 10.0)])
            self.can_repulse[b, f] = self.can_repulse[f, b] = False

    def positions(self, angles):
        return rotate(self.x0, angles, self.axes, self.groups, self.offsets)

    def objective(self, angles):
        x = self.positions(angles)
        g = np.zeros_like(x)
        score = 0.0
        for a, b, target, k in self.targets:
            vec = x[a] - x[b]
            length = np.linalg.norm(vec)
            error = length - target
            score += k * error ** 2 / 2
            grad = k * error * vec / max(length, 1e-08)
            g[a] += grad
            g[b] -= grad
        tree = cKDTree(x)
        cutoff = 2.45
        moving = tree.query_pairs(cutoff, output_type='ndarray')
        moving = moving[self.can_repulse[moving[:, 0], moving[:, 1]]]
        neighbors = tree.sparse_distance_matrix(self.fixed_tree, cutoff, output_type='coo_matrix')
        keep = np.ones(len(neighbors.row), dtype=bool)
        for a, b in self.exceptions:
            keep &= (neighbors.row != a) | (neighbors.col != b)
        for a, b, points, is_moving in [(moving[:, 0], moving[:, 1], x, True), (neighbors.row[keep], neighbors.col[keep], self.fixed, False)]:
            vec = x[a] - points[b]
            lengths = np.sqrt(np.einsum('ij,ij->i', vec, vec))
            error = lengths - cutoff
            score += 12.0 * np.dot(error, error)
            force = 24.0 * (error / np.maximum(lengths, 1e-08))[:, None] * vec
            np.add.at(g, a, force)
            if is_moving:
                np.add.at(g, b, -force)
        # The torsion penalty limits displacement from this particular starting geometry.
        score += 0.1 * np.sum(1 - np.cos(angles))
        dg = angular_gradient(x, g, self.axes, self.groups, self.offsets) + 0.1 * np.sin(angles)
        return (score, dg)

    def run(self):
        angles = np.zeros(len(self.axes))
        probe = np.random.default_rng(471).normal(size=len(angles))
        probe /= np.linalg.norm(probe)
        _, grad = self.objective(angles)
        eps = 1.e-5
        numerical = (self.objective(angles + eps*probe)[0] - self.objective(angles - eps*probe)[0]) / (2*eps)
        if not np.isclose(numerical, grad @ probe, rtol=1.e-5, atol=1.e-5):
            raise ValueError("torsion gradient disagrees with finite differences")

        final_targets = self.targets
        starts = [math.dist(self.x0[a], self.x0[b]) for a, b, _, _ in final_targets]
        for fraction in [.1, .2, .3, .4, .5, .6, .7, .8, .9, 1., 1.]:
            self.targets = [(a, b, start + fraction*(end-start), weight)
                            for start, (a, b, end, weight) in zip(starts, final_targets)]
            result = minimize(self.objective, angles, jac=True, method="L-BFGS-B",
                              bounds=[(-np.pi, np.pi)] * len(angles),
                              options={"maxiter": 350, "ftol": 1.e-10, "maxcor": 12})
            angles = result.x
            print(f"{fraction:.1f} {result.message} {result.fun:.8g}", file=sys.stderr)
            if result.success and fraction == 1.:
                break
        for i, point in zip(self.lines_by_atom, self.positions(angles)):
            row = self.lines[i]
            self.lines[i] = row[:30] + "".join(f"{v:8.3f}" for v in point) + row[54:]
        return "\n".join(self.lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matching", choices=("AD-BC", "AB-CD", "AC-BD"))
    args = parser.parse_args()
    pdb = (PANEL / "SOD3_reference.pdb").read_text()
    print(Fit(pdb, args.matching.replace("-", "")).run(), end="")
