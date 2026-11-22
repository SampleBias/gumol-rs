"""Check the Phase 4 heavy-atom repair against reference sequences and bonded geometry."""

import csv
import io
import itertools
import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from functools import cache
from pathlib import Path

import numpy as np
from openmm import app

from audit_gi_domain import angle
from audit_models import EXPECTED_SS, THREE, check, positions, topology
from build_scaffold import HERE, pinned

SEQUENCE_PINS = {
    "gi-reference.tsv": "94dde5eea68c2dc8b2fe094a97138a4e0f52961ed0b30f59e1d49794672ab164",
    "P48061-2.fasta": "81ec8d820a62ed822cd573d3fc042074520a4a2a46374134f7bfa1ef9c9368b3",
}
FF_XML = Path(app.__file__).parent / "data/amber14/protein.ff14SB.xml"


def partner_references():
    data = {name: pinned((HERE / "sources" / name).read_bytes(), sha) for name, sha in SEQUENCE_PINS.items()}
    result = {}
    chains = {"P62873": "B", "P63096": "C", "P59768": "G"}
    for row in csv.DictReader(io.StringIO(data["gi-reference.tsv"]), delimiter="\t"):
        start, end = map(int, re.match(r"CHAIN (\d+)\.\.(\d+);", row["Chain"]).groups())
        result[chains[row["Entry"]]] = (row["Entry"], row["Sequence"], start, end)
    header, *seq = data["P48061-2.fasta"].splitlines()
    check(header.startswith(">sp|P48061-2|"), "wrong CXCL12 isoform")
    mature = "".join(seq)[21:]
    result["D"] = ("P48061-2", mature, 1, len(mature))
    return result


def intervals(numbers):
    spans = []
    for n in sorted(numbers):
        if spans and n == spans[-1][1] + 1:
            spans[-1][1] = n
        else:
            spans.append([n, n])
    return spans


@cache
def templates():
    return app.ForceField(str(FF_XML))._templates


def heavy_template(name, terminal):
    return templates()[("C" if terminal else "") + ("HID" if name == "HIS" else name)]


def coverage(pdb, receptor, deposited):
    refs = {"A": ("P61073", receptor, 1, len(receptor)), **partner_references()}
    chain_spans = topology(pdb)
    check([ch for ch, _, _ in chain_spans] == list("ABCDG"), "incorrect chain inventory")
    expected = {"A": (25, len(receptor)), "B": (3, 340), "C": (1, 354), "D": (1, 62), "G": (9, 63)}
    report = {}
    for chain in pdb.topology.chains():
        ch = chain.id
        accession, seq, start, end = refs[ch]
        residues = list(chain.residues())
        ids = [int(r.id) for r in residues]
        first, last = expected[ch]
        check(ids == list(range(first, last + 1)), f"working residue coverage on chain {ch}")
        for i, r in zip(ids, residues):
            check(THREE[r.name] == seq[i-1], f"reference identity at {ch}{i}")
            template = heavy_template(r.name, i == end)
            names = {a.name for a in template.atoms if a.element.symbol != "H"}
            check(names == {a.name for a in r.atoms()}, f"heavy-atom inventory at {ch}{i}")
        mature = set(range(start, end+1))
        observed = {i for chain_id, i, _ in deposited if chain_id == ch}
        observed_atoms = sum(1 for key in deposited if key[0] == ch)
        model_atoms = sum(1 for _ in chain.atoms())
        report[ch] = {"reference": accession,
                      "observed_residue_ranges": intervals(observed),
                      "fully_modeled_residue_ranges": intervals(set(ids) - observed),
                      "deposited_heavy_atoms": observed_atoms, "modeled_heavy_atoms": model_atoms - observed_atoms, "target_author_range": [start, end],
                      "coordinate_author_range": [first, last], "absent_in_target_range": intervals(mature - set(ids)),
                      "retained_outside_target_range": intervals(set(ids) - mature)}
    return report


@cache
def ideal_geometry():
    root = ET.parse(FF_XML)
    def parameters(path, field, n):
        result = {}
        for row in root.findall(path):
            types = tuple(row.get(f"type{i}") for i in range(1, n+1))
            result[types] = result[types[::-1]] = float(row.get(field))
        return result
    return parameters("HarmonicBondForce/Bond", "length", 2), parameters("HarmonicAngleForce/Angle", "angle", 3)


def measure(xyz, added, names):
    lengths, angles = ideal_geometry()
    bond_errors, angle_errors, contacts, volumes = [], [], [], []
    keys = list(xyz)
    points = np.array([xyz[k] for k in keys])
    for site in sorted({k[:2] for k in added}):
        template = heavy_template(names[site], site == ("C", 354))
        types = {a.name: a.type for a in template.atoms if a.element.symbol != "H"}
        atoms = {a: xyz[*site, a] for a in types}
        new = {a for a in types if (*site, a) in added}
        neighbors = defaultdict(set)
        for i, j in template.bonds:
            a, b = template.atoms[i].name, template.atoms[j].name
            if a in types and b in types:
                neighbors[a].add(b)
                neighbors[b].add(a)
                if new.intersection((a, b)):
                    actual = np.linalg.norm(atoms[a]-atoms[b])
                    bond_errors.append(abs(actual - 10*lengths[types[a], types[b]]))
        for b, connected in neighbors.items():
            for a, c in itertools.combinations(sorted(connected), 2):
                if new.intersection((a, b, c)):
                    actual = angle(atoms[a], atoms[b], atoms[c])
                    angle_errors.append(abs(actual - np.degrees(angles[types[a], types[b], types[c]])))
        ca = atoms["CA"]
        volumes.append(np.linalg.det([atoms["N"]-ca, atoms["C"]-ca, atoms["CB"]-ca]))
        for a in new:
            excluded = {a} | neighbors[a] | set().union(*(neighbors[b] for b in neighbors[a]))
            near = np.flatnonzero(np.max(abs(points-atoms[a]), axis=1) < 6)
            for j in near:
                if keys[j][:2] != site or keys[j][2] not in excluded:
                    contacts.append(np.linalg.norm(points[j]-atoms[a]))
    check(min(volumes) > 0, "inverted alpha carbon at a repaired site")
    check(max(bond_errors) <= 0.09, f"repaired bond length deviation {max(bond_errors):.3f} A")
    check(max(angle_errors) <= 15, f"repaired angle deviation {max(angle_errors):.2f} degrees")
    check(min(contacts) >= 2.20, f"repaired atom contact {min(contacts):.3f} A")
    return {"max_bond_length_error_A": round(float(max(bond_errors)), 4),
            "max_bond_angle_error_deg": round(float(max(angle_errors)), 3),
            "minimum_screened_contact_A": round(float(min(contacts)), 4),
            "minimum_CA_chiral_volume_A3": round(float(min(volumes)), 4)}


def explicit_disulfides(text):
    serials = {}
    links = []
    for line in text.splitlines():
        if line.startswith("ATOM  "):
            serial = int(line[6:11])
            check(serial not in serials, "duplicate PDB serial")
            serials[serial] = (line[21], int(line[22:26]), line[12:16].strip())
        if line.startswith("CONECT"):
            a, b = [serials[int(line[j:j+5])] for j in range(6, len(line), 5)]
            check(a[0] == b[0] and a[2] == b[2] == "SG", "unexpected explicit bond")
            links.append((a[0], *sorted((a[1], b[1]))))
    check(len(links) == len(EXPECTED_SS) and set(links) == EXPECTED_SS, "explicit disulfides changed")


def audit(parent, assembled, wanted, receptor, deposited):
    before, after = (app.PDBFile(io.StringIO(s)) for s in (parent, assembled))
    source, xyz = positions(before), positions(after)
    check(not wanted.intersection(source) and xyz.keys() == source.keys() | wanted, "repair atom set differs")
    check(all(np.array_equal(v, xyz[k]) for k, v in source.items()), "parent coordinate changed")
    names = {(r.chain.id, int(r.id)): r.name for r in after.topology.residues()}
    explicit_disulfides(assembled)
    coverage_report = coverage(after, receptor, deposited)
    metrics = measure(xyz, wanted, names)
    return {"chains": coverage_report, **metrics, "parent_atoms": len(source), "total_atoms": len(xyz)}
