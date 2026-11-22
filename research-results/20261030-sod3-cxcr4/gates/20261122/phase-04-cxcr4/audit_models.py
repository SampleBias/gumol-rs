"""Check Phase 4 coordinate files against the original deposition and study panel."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import ForceField, PDBFile, PDBxFile

from build_scaffold import read_deposition

HERE = Path(__file__).resolve().parent
EXPECTED_SS = {("A", 28, 274), ("A", 109, 186), ("D", 9, 34), ("D", 11, 50)}
TM_SPANS = ((39, 63), (78, 99), (111, 130), (155, 174), (196, 216), (242, 261), (283, 302))


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def positions(pdb):
    xyz = pdb.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    check(np.isfinite(xyz).all(), "non-finite atomic coordinate")
    result = {(a.residue.chain.id, int(a.residue.id), a.name): xyz[a.index] for a in pdb.topology.atoms()}
    check(len(result) == len(xyz), "duplicate atom identifier")
    return result


def topology(pdb):
    chains = [(c.id, int(next(c.residues()).id), int(list(c.residues())[-1].id)) for c in pdb.topology.chains()]
    links = set()
    for a, b in pdb.topology.bonds():
        if a.name == b.name == "SG":
            check(a.residue.chain == b.residue.chain, "unexpected interchain disulfide")
            links.add((a.residue.chain.id, *sorted((int(a.residue.id), int(b.residue.id)))))
        if a.residue.chain.id == b.residue.chain.id == "C":
            check({a.residue.id, b.residue.id} != {"58", "180"}, "artificial peptide bond across Gi gap")
    check(links == EXPECTED_SS, "disulfide inventory changed")
    return chains


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def audit_scaffold(root):
    meta = json.loads((root / "manifest.json").read_text())
    for name, sha in meta["artifacts_sha256"].items():
        check(hashlib.sha256((root / name).read_bytes()).hexdigest() == sha, f"checksum mismatch {name}")
    with gzip.open(HERE / "sources/8k3z.cif.gz", "rt") as f:
        deposited = PDBxFile(f)
        native = positions(deposited)
    source = {k: v for k, v in native.items() if k[0] != "S"}
    pdb = PDBFile(str(root / "observed-complex.pdb"))
    coords = positions(pdb)
    check(source.keys() == coords.keys() and len(coords) == 7764, "retained atom inventory")
    check(topology(pdb) == [("A", 25, 320), ("B", 3, 340), ("C", 1, 58), ("C", 180, 354),
                            ("D", 1, 62), ("G", 9, 63)], "missing chain or gap")
    native_res = {(r.chain.id, int(r.id)): r.name for r in deposited.topology.residues() if r.chain.id != "S"}
    check({(r.chain.id, int(r.id)): r.name for r in pdb.topology.residues()} == native_res, "residue identity")
    deposited_map = rows(root / "deposition-map.tsv")
    mapped = {(r["auth_chain"], int(r["pdb_pos"])): r for r in deposited_map}
    gaps = {("C", i) for i in range(59, 180)}
    check(len(mapped) == len(deposited_map) and mapped.keys() == native_res.keys() | gaps, "incomplete deposition map")
    source_rows = read_deposition(HERE / "sources")
    schemes = {(r["pdb_strand_id"], int(r["pdb_seq_num"])): r for r in source_rows("pdbx_poly_seq_scheme")}
    accessions = {r["pdbx_strand_id"]: r["pdbx_db_accession"] for r in source_rows("struct_ref_seq")}
    observed_counts = Counter((ch, i) for ch, i, _ in source)
    missing_atoms = defaultdict(list)
    for atom in source_rows("pdbx_unobs_or_zero_occ_atoms"):
        missing_atoms[atom["auth_asym_id"], int(atom["auth_seq_id"])].append(atom["auth_atom_id"])
    for (ch, i), r in mapped.items():
        scheme = schemes[ch, i]
        check(int(r["uniprot_pos"]) == (i + 21 if ch == "D" else i) and r["label_asym"] == scheme["asym_id"]
              and r["label_seq"] == scheme["seq_id"] and r["accession"] == accessions[ch], "incorrect partner numbering or accession")
        check(r["aa"] == THREE[scheme["mon_id"]], "incorrect deposited sequence identity")
        check(int(r["observed_atoms"]) == observed_counts[ch, i] and
              r["reported_missing_atoms"] == ",".join(sorted(missing_atoms[ch, i])), "incorrect atom coverage")
    check(native_res["C", 203] == "GLY" and native_res["C", 326] == "ALA", "unexpected deposited Gi background")
    rot = np.array(meta["deposited_to_frame_rotation_rows"])
    check(np.allclose(rot.T @ rot, np.eye(3)) and np.isclose(np.linalg.det(rot), 1), "invalid rotation")
    shift = meta["origin_deposited_angstrom"]
    error = max(np.linalg.norm(coords[k] - rot @ (source[k] - shift)) for k in source)
    check(error <= .00087, "coordinate differs beyond PDB rounding")
    # Re-read serials from the exported PDB. Later full complexes have different serials.
    serials = {int(a.id): (a.residue.chain.id, int(a.residue.id), a.name) for a in pdb.topology.atoms()}
    sel = rows(root / "tm-backbone.tsv")
    expected = [(h, p, a) for h, (x, y) in enumerate(TM_SPANS, 1) for p in range(x, y + 1) for a in ("N", "CA", "C", "O")]
    check([(int(r["helix"]), int(r["chain_A_auth_pos"]), r["atom"]) for r in sel] == expected, "TM mask mismatch")
    check(all(serials[int(r["scaffold_pdb_serial"])] == ("A", int(r["chain_A_auth_pos"]), r["atom"]) for r in sel),
          "incorrect TM backbone serial")
    return coords, native_res, error


def terminal_geometry(pdb, coord, seq, templates):
    chain = next(pdb.topology.chains())
    residues = list(chain.residues())
    check([int(r.id) for r in residues] == list(range(25, len(seq) + 1)), "receptor numbering")
    xyz = np.array(list(coord.values()))
    keys = list(coord)
    lowest, max_omega_dev = np.inf, 0.
    for i, (r, aa) in enumerate(zip(residues, seq[24:]), 25):
        template = templates[r.name if r.name != "HIS" else "HID"]
        check(THREE[r.name] == aa, f"unexpected receptor identity {i}")
        expect = {a.name for a in template.atoms if a.element.symbol != "H"}
        if i == len(seq):
            expect.add("OXT")
        check(expect == {a.name for a in r.atoms()}, f"incomplete receptor {i}")
        if i <= 320:
            continue
        backbone = {a.name: coord["A", i, a.name] for a in r.atoms()}
        check(all(p[2] <= -9.999 for p in backbone.values()), f"central slab overlap {i}")
        ca = backbone["CA"]
        if aa != "G":
            check(np.dot(backbone["N"] - ca, np.cross(backbone["C"] - ca, backbone["CB"] - ca)) > 0,
                  f"inverted alpha carbon {i}")
        # The largest standard side chain is shorter than 13 A from CA.
        near = np.flatnonzero(np.max(abs(xyz - ca), axis=1) < 16)
        for name, point in backbone.items():
            allowed = {("A", i - 1, "C")} if name == "N" else {("A", i + 1, "N")} if name == "C" else set()
            other = [j for j in near if keys[j][:2] != ("A", i) and keys[j] not in allowed]
            lowest = min(lowest, np.min(np.linalg.norm(xyz[other] - point, axis=1)))
    for i in range(320, len(seq)):
        ca, c, n, ca2 = (coord["A", j, a] for j, a in ((i, "CA"), (i, "C"), (i+1, "N"), (i+1, "CA")))
        check(abs(np.linalg.norm(c - n) - 1.329) < .003, f"bad peptide length {i}")
        n1, n2 = np.cross(c - ca, n - c), np.cross(n - c, ca2 - n)
        cos = n1 @ n2 / (np.linalg.norm(n1) * np.linalg.norm(n2))
        max_omega_dev = max(max_omega_dev, 180 - np.degrees(np.arccos(np.clip(cos, -1, 1))))
    check(max_omega_dev < .25 and lowest >= 2.20, "terminal geometry threshold exceeded")
    return {"minimum_interresidue_distance_A": round(float(lowest), 4),
            "max_trans_peptide_deviation_deg": round(float(max_omega_dev), 4)}


THREE = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
                 "ARNDCQEGHILKMFPSTWYV"))


def audit(models, scaffold):
    coords, native_res, err = audit_scaffold(scaffold)
    panel = json.loads((HERE.parents[2] / "candidate-sequences.json").read_text())["sequences"]
    targets = {k: v["sequence"] for k, v in panel.items() if k.startswith("CXCR4_")}
    resmap = rows(scaffold / "receptor-map.tsv")
    check([int(r["P61073_pos"]) for r in resmap] == list(range(1, 353)), "canonical map incomplete")
    for i, r in enumerate(resmap):
        check(r["coordinate_status"] == ("observed" if 25 <= i + 1 <= 320 else "unresolved") and
              all(r[k.removeprefix("CXCR4_")] == (s[i] if i < len(s) else "-") for k, s in targets.items()),
              f"incorrect truncation or receptor mapping {i+1}")
    ff = ForceField("amber14/protein.ff14SB.xml")
    model_manifest = json.loads((models / "terminal-manifest.json").read_text())
    check(model_manifest["scaffold_sha256"] == hashlib.sha256((scaffold / "observed-complex.pdb").read_bytes()).hexdigest(),
          "terminal model manifest refers to a different scaffold")
    expected = {f"{name}-{seed}" for seed in (41001, 41002) for name in targets}
    check(set(model_manifest["models"]) == expected == {p.stem for p in models.glob("*.pdb")}, "panel inventory")
    summaries, alternatives = {}, []
    for seed in (41001, 41002):
        reference = positions(PDBFile(str(models / f"CXCR4_reference-{seed}.pdb")))
        alternatives.append(reference)
        for name, seq in targets.items():
            label = f"{name}-{seed}"
            path = models / (label + ".pdb")
            check(hashlib.sha256(path.read_bytes()).hexdigest() == model_manifest["models"][label]["sha256"], label)
            pdb = PDBFile(str(path))
            xyz = positions(pdb)
            check(topology(pdb) == [("A", 25, len(seq)), ("B", 3, 340), ("C", 1, 58), ("C", 180, 354),
                                    ("D", 1, 62), ("G", 9, 63)], "model chain boundaries")
            names = {(r.chain.id, int(r.id)): r.name for r in pdb.topology.residues()}
            check(all(names.get(k) == v for k, v in native_res.items()), "observed residue changed")
            fixed = {k for k in xyz if k[0] != "A" or 25 <= k[1] <= 320}
            check(fixed == coords.keys() and all(np.array_equal(xyz[k], coords[k]) for k in fixed), "observed atoms changed")
            for k in xyz.keys() - fixed:
                _, pos, atom = k
                if (name in ("CXCR4_E343D", "CXCR4_E343K") and pos == 343 and atom not in ("N", "CA", "C", "O")
                    or name == "CXCR4_R334X" and pos == 333 and atom == "OXT"):
                    continue
                check(np.array_equal(xyz[k], reference[k]), f"unmatched terminal atom {label}, {k}")
            summaries[label] = terminal_geometry(pdb, xyz, seq, ff._templates)
    sq = [sum((alternatives[0]["A", i, "CA"] - alternatives[1]["A", i, "CA"])**2) for i in range(321, 353)]
    distance = round(float(np.sqrt(np.mean(sq))), 4)
    check(distance > 1, "duplicate C-terminal conformations")
    return {"retained_coordinate_atoms": len(coords), "max_scaffold_coordinate_error_A": round(float(err), 6),
            "between_reference_C_tail_ca_rmsd_in_fixed_core_frame_A": distance, "models": summaries}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path)
    parser.add_argument("--scaffold", type=Path, default=HERE / "scaffold")
    args = parser.parse_args()
    print(json.dumps(audit(args.models, args.scaffold), indent=2, allow_nan=False))
