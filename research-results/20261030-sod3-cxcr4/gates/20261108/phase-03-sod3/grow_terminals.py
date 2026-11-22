#!/usr/bin/env python3
"""Grow provisional trans-peptide termini using crystal rotamers and an overlap screen."""

import argparse
import math
import random

import numpy as np

from audit_prepared_model import ONE_TO_THREE
from audit_sequence_panel import read_pinned, sha
from build_common_core import backbone_frame, peptide_omega, residues, xyz
from build_intact_panel import CORE, check_inventory, render
from build_model_targets import build

# Prespecified starting torsions in degrees. These sample geometry, not populations.
TORSIONS = [(-63, -42), (-85, 125), (-120, 130), (-75, 145)]
LIMIT = 2.20


class PlacementError(ValueError):
    pass


def place(a, b, c, length, angle, torsion):
    axis = c - b
    axis /= np.linalg.norm(axis)
    normal = np.cross(b - a, axis)
    normal /= np.linalg.norm(normal)
    theta, phi = np.radians([angle, torsion])
    radial = np.cos(phi) * np.cross(normal, axis) + np.sin(phi) * normal
    return c + length * (-np.cos(theta) * axis + np.sin(theta) * radial)


def templates(core):
    pool = {}
    for rr in core.values():
        for atoms in rr.values():
            points = {a: xyz(line) for a, line in atoms.items()}
            n, ca, c = [points[a] for a in ("N", "CA", "C")]
            if "CB" in points and np.dot(n-ca, np.cross(c-ca, points["CB"]-ca)) <= 0:
                continue
            origin, axes = backbone_frame(atoms, ("N", "CA", "C"))
            local = {a: axes.T @ (p - origin) for a, p in points.items()}
            ln, lc = np.linalg.norm(n-ca), np.linalg.norm(c-ca)
            angle = np.degrees(np.arccos(np.dot(n-ca, c-ca)/(ln*lc)))
            if 1.40 < ln < 1.52 and 1.45 < lc < 1.59 and 100 < angle < 120:
                pool.setdefault(atoms["CA"][17:20], []).append((local, ln, lc, angle))
    return pool


def trial(anchor, torsion, forward, donor, phi, psi, end):
    n, ca, c = [anchor[k] for k in ("N", "CA", "C")]
    local, ln, lc, angle = donor
    if forward:
        new_n = place(n, ca, c, 1.329, 116.2, torsion)
        new_ca = place(ca, c, new_n, ln, 121.7, 180.)
        new_c = place(c, new_n, new_ca, lc, angle, phi)
    else:
        new_c = place(c, ca, n, 1.329, 121.7, torsion)
        new_ca = place(ca, n, new_c, lc, 116.2, 180.)
        new_n = place(n, new_c, new_ca, ln, angle, psi)
    x = (new_n - new_ca) / ln
    z = np.cross(x, new_c - new_ca)
    z /= np.linalg.norm(z)
    frame = np.column_stack((x, np.cross(z, x), z))
    points = {a: new_ca + frame @ p for a, p in local.items()}
    points["O"] = place(new_n, new_ca, new_c, 1.231, 120.8, psi + 180.)
    if end:
        points["OXT"] = place(new_n, new_ca, new_c, 1.25, 116.2, psi)
    return points


def grow_chain(core, obstacles, chain, sequence, positions, pool, rng, *, allowed=None):
    if not positions:
        return {}
    step = 1 if positions[0] == max(core[chain]) + 1 else -1
    root = positions[0] - step
    anchor = {a: xyz(line) for a, line in core[chain][root].items()}
    if step == 1:
        oxygen_dihedral = math.degrees(peptide_omega(*(anchor[k] for k in ("N", "CA", "C", "O"))))
        first_torsion = oxygen_dihedral + 180.
    else:
        first_torsion = None
    history = []
    backtracks = 0
    fixed_ids, fixed_points = zip(*obstacles)
    fixed = np.array(fixed_points)
    while len(history) < len(positions):
        depth = len(history)
        i = positions[depth]
        parent, torsion = history[-1] if depth else (anchor, first_torsion)
        parent_id = (chain, i-step, "C" if step == 1 else "N")
        new_join_atom = "N" if step == 1 else "C"
        # Only the directly bonded pair is exempt. Include the other anchor atoms.
        nearby = np.flatnonzero(np.max(np.abs(fixed - parent["CA"]), axis=1) <= 16.)
        local_atoms = [(fixed_ids[k], fixed[k]) for k in nearby]
        for j, (pts, _) in zip(positions, history):
            local_atoms.extend(((chain, j, a), p) for a, p in pts.items() if np.max(np.abs(p-parent["CA"])) <= 16.)
        env = np.array([p for _, p in local_atoms])
        own = [j for j, (ident, _) in enumerate(local_atoms) if ident == parent_id]
        if len(own) != 1:
            raise ValueError(f"missing or duplicate joining atom {parent_id}")
        resname = ONE_TO_THREE[sequence[i-1]]
        for _ in range(100):
            phi, psi = rng.choice(TORSIONS)
            phi = (-73 if resname == "PRO" else phi) + rng.uniform(-8, 8)
            psi += rng.uniform(-10, 10)
            t = rng.choice([-65., -85., -120., -145., -160.]) if torsion is None else torsion
            points = trial(parent, t, step == 1, rng.choice(pool[resname]), phi, psi, i == len(sequence))
            if allowed is not None and not allowed(points):
                continue
            delta = np.array(list(points.values()))[:, None, :] - env
            sq = np.einsum("ijk,ijk->ij", delta, delta)
            sq[list(points).index(new_join_atom), own[0]] = np.inf
            if np.min(sq) >= (LIMIT + .002)**2:
                history.append((points, psi if step == 1 else phi))
                break
        else:
            backtracks += 1
            if backtracks > 120 or not history:
                raise PlacementError(f"exhausted placements at {chain}/{i} after {backtracks} retries")
            del history[-min(len(history), 3):]
    return {i: pts for i, (pts, _) in zip(positions, history)}


def grow_end(core, obstacles, chain, sequence, positions, pool, rng):
    if positions[0] == min(core[chain]) - 1:
        return grow_chain(core, obstacles, chain, sequence, positions, pool, rng)
    i = positions[0] - 1
    key = (chain, i, "O")
    j = next(k for k, (ident, _) in enumerate(obstacles) if ident == key)
    atoms = core[chain][i]
    original = atoms["O"]
    ca, c, o = [xyz(atoms[n]) for n in ("CA", "C", "O")]
    axis = (c - ca) / np.linalg.norm(c - ca)
    vector = o - c
    axial = axis * np.dot(axis, vector)
    radial = vector - axial
    near = np.array([q for ident, q in obstacles if ident[:2] != key[:2] and np.linalg.norm(q-c) < 6.])
    for degrees in [0] + [sign * a for a in range(15, 181, 15) for sign in (1, -1)]:
        if degrees:
            angle = math.radians(degrees)
            moved = c + axial + math.cos(angle)*radial + math.sin(angle)*np.cross(axis, radial)
            if np.min(np.linalg.norm(near-moved, axis=1)) < LIMIT + .002:
                continue
            atoms["O"] = original[:30] + "".join(f"{v:8.3f}" for v in moved) + "  1.00  0.00" + original[66:]
            obstacles[j] = key, xyz(atoms["O"])
        try:
            return grow_chain(core, obstacles, chain, sequence, positions, pool, rng)
        except PlacementError:
            pass
    atoms["O"] = original
    obstacles[j] = key, o
    raise PlacementError(f"no screened terminal join on {chain}/{i}")


def grow(seed):
    target = build()["targets"]["SOD3_reference"]
    sequence = target["candidate_mature_sequence"]
    core = residues(CORE.read_text())
    pool = templates(core)
    methionine = (CORE.parent / "sources/3odu-A63-MET.pdb").read_bytes()
    if sha(methionine) != "f45127c553b1bc1a4b61482554e5286d9079ee2b7a2c06aaa6abf68167a752d3":
        raise ValueError("methionine template checksum mismatch")
    pool.update(templates(residues(methionine.decode("ascii"))))
    rng = random.Random(seed)
    obstacles = [((ch, i, a), xyz(s)) for ch, rr in core.items() for i, aa in rr.items() for a,s in aa.items()]
    obstacles += [(("hetero", j, s[12:16].strip()), xyz(s))
                  for j, s in enumerate(read_pinned("2jlp.pdb").splitlines()) if s.startswith("HETATM")]
    model = {}
    for chain, rr in core.items():
        model[chain] = {}
        for positions in (list(range(min(rr)-1, 0, -1)), list(range(max(rr)+1, 223))):
            for attempt in range(4):
                try:
                    added = grow_end(core, obstacles, chain, sequence, positions, pool, rng)
                    break
                except PlacementError:
                    if attempt == 3:
                        raise
                    tip = min(rr) if positions[0] == min(rr) - 1 else max(rr)
                    rr.pop(tip)
                    obstacles[:] = [(k, p) for k, p in obstacles if k[:2] != (chain, tip)]
                    positions.insert(0, tip)
            model[chain].update(added)
            obstacles.extend(((chain,i,a), p) for i, pts in added.items() for a,p in pts.items())
    lines, serial = [], 0
    for chain, rr in core.items():
        for i in range(1, 223):
            if i in rr:
                entries = list(rr[i].values())
            else:
                entries = []
                for a, p in model[chain][i].items():
                    name = ONE_TO_THREE[sequence[i-1]]
                    entries.append(f"ATOM      0  {a:<3s} {name:3s} {chain}{i:4d}    "
                                   + "".join(f"{v:8.3f}" for v in p)
                                   + f"  1.00  0.00          {a[0]:>2s}")
            for line in entries:
                serial += 1
                lines.append(line[:6] + f"{serial:5d}" + line[11:].rstrip())
        lines.append("TER")
    result = render(lines, "SOD3_reference", [f"REMARK 950 TERMINAL GROWTH SEED {seed}."])
    check_inventory(result, target)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=74191)
    print(grow(parser.parse_args().seed), end="")
