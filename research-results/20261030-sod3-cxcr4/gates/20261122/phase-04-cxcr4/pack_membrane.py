"""Place whole POPC, TIP3P and salt molecules around a complex in the 8K3Z frame."""

from itertools import product

import numpy as np
from openmm import app, unit
from scipy.spatial import cKDTree

from build_scaffold import require


def periodic_tree(points, box):
    return cKDTree(points % box, boxsize=box)


def lipid_environment(data, protein, box, origin):
    patch = app.PDBFile(str(data/"POPC.pdb"))
    source = patch.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    size = np.array(patch.topology.getUnitCellDimensions().value_in_unit(unit.angstrom))
    repeats = np.rint(box[:2]/size[:2]).astype(int)
    require(np.all(repeats > 0) and np.allclose(repeats*size[:2], box[:2]), "box must tile the POPC unit cell")
    residues = [r for r in patch.topology.residues() if r.name == "POP"]
    atom_lists = [list(r.atoms()) for r in residues]
    names = [a.name for a in atom_lists[0]]
    require(all([a.name for a in atoms] == names for atoms in atom_lists), "inconsistent patch lipid order")
    heavy = np.array([a.element.symbol != "H" for a in atom_lists[0]])
    phosph = names.index("P")
    points = np.array([source[[a.index for a in atoms]] for atoms in atom_lists])
    phosphorus = points[:, phosph]
    centers = phosphorus % size
    zmid = np.mean(centers[:, 2])
    directions = np.sign(centers[:, 2]-zmid)
    require(sorted(np.unique(directions, return_counts=True)[1]) == [64, 64], "patch leaflet inventory")
    # Place whole molecules using their phosphorus as the periodic image anchor.
    displacement = points - phosphorus[:, None, :]
    displacement -= size*np.rint(displacement/size)
    centered = centers[:, None, :] + displacement - [0., 0., zmid]
    obstacles = periodic_tree(protein, box)
    lipids, leaflets, distances = [], [], []
    for x, y in product(range(repeats[0]), range(repeats[1])):
        xyz = centered + [x*size[0], y*size[1], origin[2]]
        local = xyz[:, heavy, :]
        near = obstacles.query((local % box).reshape(-1, 3))[0].reshape(local.shape[:2])
        lipids.extend(xyz)
        leaflets.extend(directions)
        distances.extend(near.min(axis=1))
    distances = np.array(distances)
    leaflets = np.array(leaflets)
    removed = max(np.sum((leaflets == side) & (distances < 3.0)) for side in (-1, 1))
    keep = np.ones(len(lipids), dtype=bool)
    for side in (-1, 1):
        indices = np.flatnonzero(leaflets == side)
        keep[indices[np.argsort(distances[indices], kind="stable")[:removed]]] = False
    minimum = float(min(distances[keep]))
    require(minimum >= 3.0 and removed > 0, "protein-lipid overlap or empty insertion")
    kept = np.array(lipids)[keep]
    template = residues[0]
    both = [float(np.mean(kept[leaflets[keep] == side, phosph, 2])-origin[2]) for side in (-1, 1)]
    return template, kept, kept[:, heavy, :].reshape(-1, 3), {
        "lipids_per_leaflet": len(kept)//2, "removed_per_leaflet": int(removed),
        "protein_lipid_min_A": round(minimum, 4), "mean_phosphorus_z_relative_to_membrane_A": both}


def hydrate(data, obstacles, box, origin, charge, seed):
    source = app.PDBFile(str(data/"tip3p.pdb"))
    pos = source.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    residues = list(source.topology.residues())
    require(all([a.name for a in r.atoms()] == ["O", "H1", "H2"] for r in residues), "TIP3P atom order")
    waters = pos.reshape(-1, 3, 3)
    size = np.array(source.topology.getUnitCellDimensions().value_in_unit(unit.angstrom))
    internal = waters-waters[:, :1, :]
    internal -= size*np.rint(internal/size)
    # Keep the source water density and geometry. Only the cut faces need periodic cleanup.
    tiles = np.ceil(box/size).astype(int)
    oxygen = waters[:, 0, :] % size
    tree = periodic_tree(obstacles, box)
    selected = []
    for index in product(*(range(n) for n in tiles)):
        xyz = oxygen + np.array(index)*size
        mask = np.all(xyz < box, axis=1) & (abs(xyz[:, 2]-origin[2]) >= 15.0) & (tree.query(xyz % box)[0] >= 3.0)
        selected.extend(xyz[mask, None, :]+internal[mask])
    coords = np.array(selected)
    clashes = periodic_tree(coords[:, 0, :], box).query_pairs(2.4, output_type="ndarray")
    removed = set()
    for i, j in sorted(map(tuple, clashes)):
        if i not in removed:
            removed.add(j)
    coords = np.delete(coords, sorted(removed), axis=0)
    salt = round(len(coords)*0.15/55.4)
    n_na, n_cl = salt+max(0, -charge), salt+max(0, charge)
    rng = np.random.default_rng(seed)
    chosen = []
    for j in rng.permutation(len(coords)):
        p = coords[j, 0, :]
        if abs(p[2]-origin[2]) < 25 or tree.query(p)[0] < 5.0:
            continue
        if chosen:
            d = coords[chosen, 0, :]-p
            d -= box*np.rint(d/box)
            if np.min(np.linalg.norm(d, axis=1)) < 5.0:
                continue
        chosen.append(j)
        if len(chosen) == n_na+n_cl:
            break
    require(len(chosen) == n_na+n_cl, "insufficient salt sites")
    ions = coords[chosen, 0, :]
    water = np.delete(coords, chosen, axis=0)
    distance = periodic_tree(water[:, 0, :], box).query(water[:, 0, :], k=2)[0][:, 1].min()
    require(distance >= 2.2, f"water oxygen separation {distance:.3f} A")
    return residues[0], water, ions[:n_na], ions[n_na:], {
        "water_molecules": len(water), "sodium": n_na, "chloride": n_cl,
        "water_lattice_repeats": tiles.tolist(), "water_OO_min_A": round(float(distance), 4),
        "salt_pairs": salt, "waters_removed_at_short_contacts": len(removed)}


def pack(data, protein, box, shift, charge, seed):
    lip, lipid_xyz, lipid_heavy, measurements = lipid_environment(data, protein, box, shift)
    wat, water_xyz, na, cl, other = hydrate(data, np.vstack([protein, lipid_heavy]), box, shift, charge, seed)
    return lip, lipid_xyz, wat, water_xyz, na, cl, measurements | other
