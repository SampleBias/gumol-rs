"""Measure a proposed Giα insert after PDB readback in its parent complex."""

import io

import numpy as np
from openmm.app import ForceField, PDBFile

from audit_models import THREE, check, positions


def angle(a, b, c):
    u, v = a-b, c-b
    cos = np.dot(u, v) / (np.linalg.norm(u)*np.linalg.norm(v))
    return np.degrees(np.arccos(np.clip(cos, -1, 1)))


def trans_deviation(a, b, c, d):
    u, v = np.cross(b-a, c-b), np.cross(c-b, d-c)
    return 180-angle(u, np.zeros(3), v)


def dihedral(a, b, c, d):
    axis = c - b
    axis /= np.linalg.norm(axis)
    first, last = np.cross(b - a, axis), np.cross(axis, d - c)
    return np.degrees(np.arctan2(np.dot(np.cross(first, last), axis), np.dot(first, last)))


def closest_contacts(insert, surroundings):
    keys = list(surroundings)
    xyz = np.array(list(surroundings.values()))
    minimum = np.inf
    for (_, i, atom), p in insert.items():
        near = np.flatnonzero(np.max(np.abs(xyz-p), axis=1) <= 4)
        for j in near:
            ch, pos, other = keys[j]
            if ch == "C" and (pos == i or (pos, atom, other) in [(i-1, "N", "C"), (i+1, "C", "N")]):
                continue
            minimum = min(minimum, np.linalg.norm(xyz[j]-p))
    return minimum


def measure(insert_pdb, parent, sequence, placed_domain):
    pdb = PDBFile(io.StringIO(insert_pdb))
    insert = positions(pdb)
    residues = list(pdb.topology.residues())
    check([(r.chain.id, int(r.id)) for r in residues] == [("C", i) for i in range(59, 180)], "Gi insert numbering")
    templates = ForceField("amber14/protein.ff14SB.xml")._templates
    xyz = parent | insert
    check(len(xyz) == len(parent)+len(insert), "Gi insert replaces observed atoms")
    lengths, omegas, angles, carbonyls, volumes = [], [], [], [], []
    for r in residues:
        i = int(r.id)
        check(THREE[r.name] == sequence[i], f"Gi identity at {i}")
        template = templates["HID" if r.name == "HIS" else r.name]
        check({a.name for a in template.atoms if a.element.symbol != "H"} == {a.name for a in r.atoms()},
              f"incomplete Gi residue {i}")
        n, ca, c = (xyz["C", i, a] for a in ("N", "CA", "C"))
        angles.append(angle(n, ca, c))
        if r.name != "GLY":
            volumes.append(np.linalg.det([n-ca, c-ca, xyz["C", i, "CB"]-ca]))
        if r.name in ("ILE", "THR"):
            cb = xyz["C", i, "CB"]
            arm = "CG1" if r.name == "ILE" else "OG1"
            volumes.append(np.linalg.det([ca-cb, xyz["C", i, arm]-cb, xyz["C", i, "CG2"]-cb]))
    for i in range(58, 180):
        ca, c, o, n, ca2 = [xyz["C", j, a] for j, a in ((i, "CA"), (i, "C"), (i, "O"), (i+1, "N"), (i+1, "CA"))]
        lengths.append(np.linalg.norm(c-n))
        omegas.append(trans_deviation(ca, c, n, ca2))
        angles.extend([angle(ca, c, n), angle(c, n, ca2)])
        carbonyls.append(angle(o, c, n))
    core = [k for k in placed_domain if k[1] == "CA" and 67 <= k[0] <= 172]
    rms = np.sqrt(np.mean([np.sum((insert["C", *k]-placed_domain[k])**2) for k in core]))
    hinged = {}
    for i in (*range(58, 71), *range(168, 181)):
        n, ca, c = (xyz["C", i, atom] for atom in ("N", "CA", "C"))
        hinged[str(i)] = [round(float(dihedral(xyz["C", i-1, "C"], n, ca, c)), 2),
                          round(float(dihedral(n, ca, c, xyz["C", i+1, "N"])), 2)]

    def bounds(values):
        return [float(min(values)), float(max(values))]
    return {"added_residues": len(residues), "added_heavy_atoms": len(insert), "peptide_CN_range_A": bounds(lengths),
            "max_trans_deviation_deg": float(max(omegas)), "backbone_angle_range_deg": bounds(angles),
            "OCN_angle_range_deg": bounds(carbonyls), "minimum_chiral_volume_A3": float(min(volumes)),
            "minimum_interresidue_contact_A": float(closest_contacts(insert, xyz)),
            "central_CA_RMSD_from_placed_donor_A": float(rms), "hinge_phi_psi_deg": hinged}


def qualify(metrics):
    # Broad static rejection limits on the printed coordinates. These are development checks.
    for name, low, high in [("peptide_CN_range_A", 1.20, 1.45), ("backbone_angle_range_deg", 95, 135),
                            ("OCN_angle_range_deg", 105, 140)]:
        x, y = metrics[name]
        check(low <= x <= y <= high, f"Gi geometry outside {name}: {x}, {y}")
    check(metrics["max_trans_deviation_deg"] <= 25, "distorted Gi peptide plane")
    check(metrics["minimum_chiral_volume_A3"] > 0, "inverted Gi stereocentre")
    check(metrics["minimum_interresidue_contact_A"] >= 2.20, "Gi interresidue clash")
    check(metrics["central_CA_RMSD_from_placed_donor_A"] <= 1.5, "Gi donor core moved too far")
    # Ala59 has positive phi in 2GTP. Gly60 can occupy either side.
    check(all(phi < 0 for i, (phi, _) in metrics["hinge_phi_psi_deg"].items() if i not in {"59", "60"}),
          "unexpected positive phi in a modeled hinge")


def audit_assembly(parent_text, assembled_text, insert_text):
    parent, merged, patch = (PDBFile(io.StringIO(s)) for s in (parent_text, assembled_text, insert_text))
    original, actual, added = (positions(p) for p in (parent, merged, patch))
    check(not original.keys() & added.keys() and actual.keys() == original.keys() | added.keys(),
          "merged atom inventory differs")
    for source in (original, added):
        check(all(np.array_equal(p, actual[k]) for k, p in source.items()), "merged coordinates changed")
    expected_names = {(r.chain.id, int(r.id)):r.name for p in (parent, patch) for r in p.topology.residues()}
    check({(r.chain.id, int(r.id)):r.name for r in merged.topology.residues()} == expected_names, "residue identity changed")
    check([c.id for c in merged.topology.chains()] == list("ABCDG"), "incorrect merged chains")
    chain, = [c for c in merged.topology.chains() if c.id == "C"]
    check([int(r.id) for r in chain.residues()] == list(range(1, 355)), "Gi residue numbering")
    def bond_keys(pdb):
        return {frozenset((a.residue.chain.id, int(a.residue.id), a.name) for a in bond) for bond in pdb.topology.bonds()}
    bonds = bond_keys(merged)
    expected = bond_keys(parent) | bond_keys(patch)
    expected.update(frozenset([("C", i, "C"), ("C", i+1, "N")]) for i in (58, 179))
    check(bonds == expected, "merged bond inventory differs")
    closest = closest_contacts(added, original)
    check(closest >= 2.2, f"Gi domain clashes with a parent atom at {closest:.4f} A")
    return {"retained_parent_atoms": len(original), "total_atoms": len(actual),
            "minimum_insert_to_parent_distance_A": round(float(closest), 4)}
