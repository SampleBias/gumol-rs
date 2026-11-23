"""Read back the mature CXCR4 complexes and measure the new terminal joins."""

import io
from collections import defaultdict
from itertools import combinations

import numpy as np
from openmm import app

from audit_gi_domain import angle, dihedral, trans_deviation
from audit_models import THREE, check, positions, topology
from audit_partner_atoms import explicit_disulfides, heavy_template, ideal_geometry, templates

NEW = {"A": set(range(1, 25)), "B": {2}, "C": set(), "D": set(range(63, 69)),
       "G": set(range(2, 9)) | set(range(64, 69))}


def residue_geometry(coord, site, residue, terminal_prefix=""):
    lengths, angles = ideal_geometry()
    template = templates()[terminal_prefix+("HID" if residue == "HIS" else residue)]
    points = {a.name: coord[*site, a.name] for a in template.atoms if a.element.symbol != "H"}
    neighbors = defaultdict(list)
    bond_errors, angle_errors = [], []
    for j, k in template.bonds:
        a, b = template.atoms[j], template.atoms[k]
        if a.name in points and b.name in points:
            neighbors[a].append(b)
            neighbors[b].append(a)
            bond_errors.append(abs(np.linalg.norm(points[a.name]-points[b.name])-10*lengths[a.type,b.type]))
    for b, connected in neighbors.items():
        for a, c in combinations(connected, 2):
            angle_errors.append(abs(angle(points[a.name],points[b.name],points[c.name])-np.degrees(angles[a.type,b.type,c.type])))
    check(max(bond_errors) <= .09 and max(angle_errors) <= 15,
          f"heavy-atom geometry at {site}: {max(bond_errors):.4f} A, {max(angle_errors):.2f} degrees")
    return max(bond_errors), max(angle_errors)


def audit(text, parent, sequences):
    pdb = app.PDBFile(io.StringIO(text))
    source = positions(app.PDBFile(io.StringIO(parent)))
    coord = positions(pdb)
    explicit_disulfides(text)
    check(topology(pdb) == [(ch, *sequences[ch][1:]) for ch in "ABCDG"], "chain endpoints differ")
    retained = {k: p for k, p in source.items() if k[:2] != ("C", 1)}
    old = {k for k in coord if k[1] not in NEW[k[0]]}
    check(old == retained.keys() and all(np.array_equal(coord[k], retained[k]) for k in old if k != ("G", 63, "O")),
          "retained atom inventory or coordinate differs")
    g = ("G", 63)
    ca, c = (source[*g, a] for a in ("CA", "C"))
    old_o, new_o = source[*g, "O"]-c, coord[*g, "O"]-c
    axis = (c-ca)/np.linalg.norm(c-ca)
    check(abs(np.linalg.norm(old_o)-np.linalg.norm(new_o)) < .002 and abs(np.dot(old_o-new_o, axis)) < .002,
          "G63 carbonyl rotation changed its bond geometry")
    keys = list(coord)
    xyz = np.array(list(coord.values()))
    lengths, angles, deviations, contacts = [], [], [], []
    bond_errors, angle_errors = [], []
    termini = {}
    for chain in pdb.topology.chains():
        ch = chain.id
        sequence, start, end = sequences[ch]
        residues = list(chain.residues())
        check([int(r.id) for r in residues] == list(range(start, end+1)), f"numbering in {ch}")
        for i, r in zip(range(start, end+1), residues):
            check(THREE[r.name] == sequence[i-1], f"identity at {ch}{i}")
            expected = {a.name for a in heavy_template(r.name, i == end).atoms if a.element.symbol != "H"}
            check(expected == {a.name for a in r.atoms()}, f"atom inventory at {ch}{i}")
            if i not in NEW[ch]:
                continue
            atoms = {a.name: coord[ch, i, a.name] for a in r.atoms()}
            be, ae = residue_geometry(coord, (ch,i), r.name, "N" if i == start else "C" if i == end else "")
            bond_errors.append(be)
            angle_errors.append(ae)
            ca = atoms["CA"]
            if "CB" in atoms:
                check(np.linalg.det([atoms[a]-ca for a in ("N", "C", "CB")]) > 0, f"chirality at {ch}{i}")
            if r.name in ("ILE", "THR"):
                cb = atoms["CB"]
                arm = "CG1" if r.name == "ILE" else "OG1"
                check(np.linalg.det([atoms[a]-cb for a in ("CA", arm, "CG2")]) > 0, f"beta chirality at {ch}{i}")
            for a, p in atoms.items():
                near = np.flatnonzero(np.max(abs(xyz-p), axis=1) < 4)
                excluded = {(ch, i-1, "C")} if a == "N" else {(ch, i+1, "N")} if a == "C" else set()
                contacts.extend(np.linalg.norm(xyz[j]-p) for j in near if keys[j][:2] != (ch, i) and keys[j] not in excluded)
        for i in sorted((NEW[ch] | {j-1 for j in NEW[ch]}) & set(range(start, end))):
            ca, c, o, n, next_ca = (coord[ch, j, a] for j, a in ((i, "CA"), (i, "C"), (i, "O"), (i+1, "N"), (i+1, "CA")))
            lengths.append(np.linalg.norm(c-n))
            angles.extend([angle(ca, c, n), angle(c, n, next_ca), angle(o, c, n)])
            deviations.append(trans_deviation(ca, c, n, next_ca))
        termini[ch] = [start, end]
    check(min(lengths) >= 1.25 and max(lengths) <= 1.42, f"new peptide C-N range {min(lengths):.4f}..{max(lengths):.4f}")
    check(min(angles) >= 100 and max(angles) <= 135, f"new peptide angle range {min(angles):.2f}..{max(angles):.2f}")
    check(max(deviations) <= 15, f"maximum new trans deviation {max(deviations):.2f}")
    check(min(contacts) >= 2.20, f"minimum terminal interresidue contact {min(contacts):.4f}")
    return {"chain_ranges": termini, "heavy_atoms": len(coord), "new_heavy_atoms": len(coord)-len(old),
            "max_new_bond_error_A": round(float(max(bond_errors)), 4),
            "max_new_angle_error_deg": round(float(max(angle_errors)), 3),
            "new_residues": sum(map(len, NEW.values())),
            "min_new_contact_A": round(float(min(contacts)), 4),
            "new_peptide_CN_range_A": [round(float(min(lengths)), 4), round(float(max(lengths)), 4)],
            "max_new_trans_deviation_deg": round(float(max(deviations)), 3),
            "new_peptide_angle_range_deg": [round(float(min(angles)), 3), round(float(max(angles)), 3)],
            "G63_phi_deg": round(float(dihedral(coord["G",62,"C"], *(coord["G",63,a] for a in ("N","CA","C")))), 2)}


def check_receptor_fit(placed, fixed, sequence):
    """Screen a fitted N-terminus at PDB precision before choosing a starting model."""
    new = {("A", i, a): np.round(p, 3) for (i, a), p in placed.items()}
    xyz = fixed | new
    keys = list(xyz)
    points = np.array(list(xyz.values()))
    from scipy.spatial import cKDTree
    tree = cKDTree(points)
    for (ch, i, a), p in new.items():
        check(p[2] >= 10., "N-terminus crosses central slab")
        for j in tree.query_ball_point(p, 2.20):
            k = keys[j]
            if k[:2] == (ch, i) or (a == "C" and k == (ch, i+1, "N")) or (a == "N" and k == (ch, i-1, "C")):
                continue
            raise ValueError(f"new short contact at {ch}{i}:{a} with {k}")
    names = {aa: name for name, aa in THREE.items()}
    for i in range(1, 25):
        residue_geometry(xyz, ("A", i), names[sequence[i-1]], "N" if i == 1 else "")
        ca, c, o, n, ca2 = (xyz["A", j, a] for j, a in ((i,"CA"),(i,"C"),(i,"O"),(i+1,"N"),(i+1,"CA")))
        angles = [angle(ca,c,n), angle(c,n,ca2), angle(o,c,n)]
        check(1.25 <= np.linalg.norm(c-n) <= 1.42 and min(angles) >= 100 and max(angles) <= 135
              and trans_deviation(ca,c,n,ca2) <= 15, f"N-terminal peptide geometry at A{i}")
