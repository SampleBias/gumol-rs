"""Build the observed 8K3Z complex and canonical CXCR4 selections for Phase 4."""

import argparse
import csv
import gzip
import io
import json
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openmm.app.internal.pdbx.reader.PdbxReader import PdbxReader

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[2]
sys.path.insert(0, str(STUDY))
from prepare_candidate_sequences import AA, digest, mutate

CIF_SHA = "1a46db86edcdb1a84b8194198652e769667aaafb78f16de0af4bc7143ffa7169"
FASTA_SHA = "bf8272d554fb8faa1159ffa93db85dcdb64063cfdc8b8ebf8965a9cd4df6372d"
ACCESSIONS = {"A": "P61073", "B": "P62873", "C": "P63096", "D": "P48061", "G": "P59768"}
# UniProt P61073, entry 213, TRANSMEM features in canonical numbering.
TM = [(39, 63), (78, 99), (111, 130), (155, 174), (196, 216), (242, 261), (283, 302)]
BACKBONE = ("N", "CA", "C", "O")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pinned(data, expected):
    require(digest(data) == expected, "source SHA-256 mismatch")
    return data.decode("ascii")


def read_deposition(sources):
    blocks = []
    raw = gzip.decompress((sources / "8k3z.cif.gz").read_bytes())
    PdbxReader(io.StringIO(pinned(raw, CIF_SHA))).read(blocks)
    block, = blocks

    def rows(name):
        table = block.getObj(name)
        return [dict(zip(table.getAttributeList(), row)) for row in table.getRowList()]

    assembly, = rows("pdbx_struct_assembly_gen")
    op, = rows("pdbx_struct_oper_list")
    require((assembly["assembly_id"], assembly["oper_expression"], assembly["asym_id_list"], op["id"])
            == ("1", "1", "A,B,C,D,E,F", "1"), "unexpected assembly")
    matrix = [[float(op[f"matrix[{i}][{j}]"]) for j in range(1, 4)] for i in range(1, 4)]
    require(np.array_equal(matrix, np.eye(3)) and all(float(op[f"vector[{i}]"]) == 0 for i in (1, 2, 3)),
            "assembly requires a nonidentity transform")
    return rows


def panel(sources):
    fasta = pinned((sources / "P61073.fasta").read_bytes(), FASTA_SHA)
    ref = "".join(fasta.splitlines()[1:])
    require(len(ref) == 352 and ref[333] == "R", "unexpected receptor sequence")
    expected = {"reference": ref, "R334X": ref[:333], "E343K": mutate(ref, [(343, "E", "K")]),
                "E343D": mutate(ref, [(343, "E", "D")])}
    saved = json.loads((STUDY / "candidate-sequences.json").read_text())["sequences"]
    require({k for k in saved if k.startswith("CXCR4_")} == {"CXCR4_" + k for k in expected},
            "unexpected CXCR4 panel membership")
    for name, seq in expected.items():
        require(saved["CXCR4_" + name] == {"sequence": seq, "length": len(seq), "sha256": digest(seq.encode())},
                f"study panel disagrees at {name}")
    return expected


def read_atoms(rows):
    by_residue = defaultdict(dict)
    for r in rows("atom_site"):
        ch = r["auth_asym_id"]
        if ch == "S":
            continue
        require(ch in ACCESSIONS and r["group_PDB"] == "ATOM" and r["pdbx_PDB_model_num"] == "1"
                and r["label_alt_id"] == "." and r["pdbx_PDB_ins_code"] == "?" and float(r["occupancy"]) == 1,
                "unsupported atom or alternate location")
        key = ch, int(r["auth_seq_id"])
        name = r["auth_atom_id"]
        require(name not in by_residue[key] and r["type_symbol"] in ("C", "N", "O", "S"), f"unexpected atom {key} {name}")
        by_residue[key][name] = r
    return by_residue


def coordinate(atom):
    return np.array([float(atom["Cartn_" + axis]) for axis in "xyz"])


def unit(vector):
    length = np.linalg.norm(vector)
    require(np.isfinite(length) and length > 1e-8, "degenerate membrane reference frame")
    return vector / length


def membrane_frame(atoms):
    edges = []
    for i, (first, last) in enumerate(TM):
        start, end = (np.mean([coordinate(atoms["A", pos]["CA"]) for pos in positions], axis=0)
                      for positions in (range(first, first + 4), range(last - 3, last + 1)))
        edges.append((start, end) if i % 2 == 0 else (end, start))
    outside, inside = np.array(edges).transpose(1, 0, 2)
    directions = np.array([unit(v) for v in outside - inside])
    z = unit(directions.mean(axis=0))
    origin = (inside + outside).mean(axis=0) / 2
    toward_tm1 = (outside[0] + inside[0]) / 2 - origin
    x = unit(toward_tm1 - z * np.dot(z, toward_tm1))
    rotation = np.array([x, np.cross(z, x), z])
    require(np.isclose(np.linalg.det(rotation), 1) and np.all((outside - inside) @ z > 0), "incorrect frame handedness or sign")
    angles = [np.degrees(np.arccos(np.clip(z @ unit(np.delete(directions, i, axis=0).mean(axis=0)), -1, 1)))
              for i in range(len(TM))]
    return origin, rotation, angles


def write_table(path, header, records):
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def residue_map(rows, atoms, ref):
    aligns = {r["pdbx_strand_id"]: r for r in rows("struct_ref_seq")}
    reference = {r["entity_id"]: "".join(r["pdbx_seq_one_letter_code"].split()) for r in rows("struct_ref")}
    missing = defaultdict(list)
    for r in rows("pdbx_unobs_or_zero_occ_atoms"):
        missing[r["auth_asym_id"], int(r["auth_seq_id"])].append(r["auth_atom_id"])
    declared_gaps = {(r["auth_asym_id"], int(r["auth_seq_id"])) for r in rows("pdbx_unobs_or_zero_occ_residues")
                     if r["auth_asym_id"] in ACCESSIONS}
    records, gaps, observed = [], set(), set()
    for r in rows("pdbx_poly_seq_scheme"):
        ch = r["pdb_strand_id"]
        if ch == "S":
            continue
        a = aligns[ch]
        label, pos = int(r["seq_id"]), int(r["pdb_seq_num"])
        db = int(a["db_align_beg"]) + label - int(a["seq_align_beg"])
        aa = AA[r["mon_id"]]
        require(a["pdbx_db_accession"] == ACCESSIONS[ch] and int(a["db_align_beg"]) <= db <= int(a["db_align_end"])
                and aa == reference[r["entity_id"]][db - int(a["db_align_beg"])], f"reference mapping conflict {ch}/{pos}")
        if ch == "A":
            require(db == pos and aa == ref[db - 1], f"receptor mismatch {pos}")
        res_atoms = atoms.get((ch, pos), {})
        if res_atoms:
            require(all((x["label_asym_id"], int(x["label_seq_id"]), x["auth_comp_id"]) ==
                        (r["asym_id"], label, r["mon_id"]) for x in res_atoms.values()), f"atom label mismatch {ch}/{pos}")
            require(set(BACKBONE) <= res_atoms.keys() | set(missing[ch, pos]), f"unreported backbone gap {ch}/{pos}")
            observed.add((ch, pos))
        else:
            gaps.add((ch, pos))
        absent = sorted(missing[ch, pos])
        require(not res_atoms.keys() & set(absent), f"missing atom present {ch}/{pos}")
        records.append((ch, pos, r["asym_id"], label, ACCESSIONS[ch], db, aa, len(res_atoms), ",".join(absent)))
    require(gaps == declared_gaps and observed == set(atoms), "observed residue inventory disagrees with mmCIF")
    return records


def write_scaffold(path, rows, atoms, origin, rotation):
    lines = ["REMARK 950 OBSERVED 8K3Z COORDINATES IN A GEOMETRIC MEMBRANE FRAME.",
             "REMARK 950 AUTHOR CHAINS. GI-ALPHA BREAK AT C58/C180. INCOMPLETE STRUCTURE."]
    serials, bonds = {}, []
    for r in rows("struct_conn"):
        ch, other = r["ptnr1_auth_asym_id"], r["ptnr2_auth_asym_id"]
        if ch == other == "S":
            continue
        i, j = int(r["ptnr1_auth_seq_id"]), int(r["ptnr2_auth_seq_id"])
        require(ch == other and r["conn_type_id"] == "disulf"
                and all(r[f"ptnr{k}_label_atom_id"] == "SG" for k in (1, 2)), "unsupported connection")
        bonds.append((ch, i, j))
        lines.append(f"SSBOND {len(bonds):3d} CYS {ch} {i:4d}    CYS {ch} {j:4d}")
    serial = 0
    prev = None
    for (ch, pos), residue in sorted(atoms.items()):
        if prev and prev != (ch, pos - 1):
            lines.append("TER")
        prev = ch, pos
        for name, r in residue.items():
            serial += 1
            serials[ch, pos, name] = serial
            x, y, z = rotation @ (coordinate(r) - origin)
            lines.append(f"ATOM  {serial:5d}  {name:<3s} {r['auth_comp_id']:3s} {ch}{pos:4d}    "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}{float(r['occupancy']):6.2f}{float(r['B_iso_or_equiv']):6.2f}"
                         f"          {r['type_symbol']:>2s}")
    lines.append("TER")
    for ch, i, j in bonds:
        lines.append(f"CONECT{serials[ch, i, 'SG']:5d}{serials[ch, j, 'SG']:5d}")
    path.write_text("\n".join([*lines, "END", ""]), encoding="ascii")
    return serials, bonds


def build(out, sources):
    rows = read_deposition(sources)
    targets = panel(sources)
    atoms = read_atoms(rows)
    records = residue_map(rows, atoms, targets["reference"])
    origin, rotation, angles = membrane_frame(atoms)
    serials, bonds = write_scaffold(out / "observed-complex.pdb", rows, atoms, origin, rotation)
    write_table(out / "deposition-map.tsv",
                ["auth_chain", "pdb_pos", "label_asym", "label_seq", "accession", "uniprot_pos", "aa",
                 "observed_atoms", "reported_missing_atoms"], records)
    residues = []
    for pos in range(1, len(targets["reference"]) + 1):
        helix = next((f"TM{i}" for i, (a, b) in enumerate(TM, 1) if a <= pos <= b), "")
        residues.append([pos, "observed" if ("A", pos) in atoms else "unresolved", helix,
                         *(seq[pos - 1] if pos <= len(seq) else "-" for seq in targets.values())])
    write_table(out / "receptor-map.tsv", ["P61073_pos", "coordinate_status", "helix", *targets], residues)
    selection = [(i, pos, atom, serials["A", pos, atom]) for i, (a, b) in enumerate(TM, 1)
                 for pos in range(a, b + 1) for atom in BACKBONE]
    write_table(out / "tm-backbone.tsv", ["helix", "chain_A_auth_pos", "atom", "scaffold_pdb_serial"], selection)
    ca_z = {ch: round(float(np.mean([rotation[2] @ (coordinate(x["CA"]) - origin)
                                     for (c, _), x in atoms.items() if ch == c])), 4) for ch in ACCESSIONS}
    require(ca_z["D"] > 0 and all(ca_z[ch] < 0 for ch in "BCG"), "partner centroids on unexpected sides")
    report = {
        "schema_version": 1, "scope": "Observed coordinate scaffold only", "sources_uncompressed_sha256":
        {"8k3z.cif": CIF_SHA, "P61073.fasta": FASTA_SHA}, "assembly": 1, "omitted_auth_chains": ["S"],
        "retained": {ch: {"accession": acc, "atoms": sum(len(r) for (c, _), r in atoms.items() if c == ch)}
                     for ch, acc in ACCESSIONS.items()},
        "author_numbered_disulfides": bonds, "tm_backbone_atoms": len(selection),
        "origin_deposited_angstrom": origin.tolist(), "deposited_to_frame_rotation_rows": rotation.tolist(),
        "leave_one_helix_out_tilt_degrees": [round(float(v), 4) for v in angles], "mean_ca_z_angstrom": ca_z,
        "artifacts_sha256": {p.name: digest(p.read_bytes()) for p in sorted(out.iterdir())},
    }
    (out / "manifest.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new output directory")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output directory already exists")
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        staged = Path(tmp) / "scaffold"
        staged.mkdir()
        build(staged, HERE / "sources")
        staged.rename(args.output)


if __name__ == "__main__":
    main()
