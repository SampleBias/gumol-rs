"""Identify the four protein chains independently in the serialized reduced-state Amber inputs."""

import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import re

import numpy as np

from audit_sequence_panel import AA, PANEL, read_pinned, sha

HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def topology(path):
    fields = {key:[] for key in ("POINTERS", "ATOM_NAME", "RESIDUE_POINTER", "RESIDUE_LABEL")}
    target = None
    with path.open() as stream:
        for line in stream:
            if line.startswith("%FLAG "):
                target = fields.get(line.split()[1])
            elif target is not None:
                if line.startswith("%FORMAT"):
                    fmt = re.fullmatch(r"%FORMAT\(\d+([aIiA])(\d+)\)\s*", line)
                    if not fmt:
                        raise ValueError("unsupported Amber section format")
                    width = int(fmt[2])
                    convert = int if fmt[1].upper()=="I" else str.strip
                elif not line.startswith("%"):
                    line = line.rstrip()
                    target.extend(convert(line[i:i+width]) for i in range(0, len(line), width))
    n = fields["POINTERS"][0]
    names = fields["ATOM_NAME"]
    residues = fields["RESIDUE_LABEL"]
    start = fields["RESIDUE_POINTER"]
    if len(names)!=n or len(residues)!=len(start) or start[0]!=1 or any(a>=b for a,b in zip(start,start[1:])):
        raise ValueError("inconsistent Amber residue boundaries")
    return names, residues, start+[n+1]


def coordinate_prefix(path, natoms, count):
    with path.open() as stream:
        next(stream)
        if int(next(stream).split()[0]) != natoms:
            raise ValueError("Amber coordinate count differs from topology")
        values = [float(line[i:i+12]) for line in itertools.islice(stream, (3*count+5)//6)
                  for i in range(0, len(line.rstrip()), 12)]
    return np.array(values[:3*count]).reshape(count, 3)


def pdb_sites():
    sites = {}
    for line in read_pinned("2jlp.pdb").splitlines():
        if not line.startswith(("ATOM  ","HETATM")) or line[16] not in " A":
            continue
        key = line[21], int(line[22:26]), line[12:16].strip()
        sites[key] = np.array([float(line[i:i+8]) for i in (30,38,46)])
    return sites


def confirm_selection(rows, name, discovered):
    identities = set()
    common = set()
    for row in rows:
        chain, residue, atom = row["chain"], int(row["mature_or_hetero"]), row["atom"]
        if atom == "SG/OG_by_construct":
            atom = "OG" if name=="SOD3_C195S_mature" else "SG"
        key = chain, residue, atom
        if row["precursor"] != (str(residue+18) if residue<=222 else "") or discovered.get(key)!=int(row[name]):
            raise ValueError(f"Amber endpoint identity mismatch for {name} {key}")
        selected = row["selection"], key
        if selected in identities:
            raise ValueError("duplicate endpoint within a selection")
        identities.add(selected)
        if row["selection"]=="core_backbone":
            common.add(key)
    expected = {(c,r,a) for c in "ABCD" for r in range(39,203) for a in ("N","CA","C","O")}
    if common != expected:
        raise ValueError("incomplete common backbone")
    secondary = {"metal_ion":((225,"CU"),(226,"ZN")), "Asn89_glycosylation_site":((89,"ND2"),),
                 "panel_position":tuple((r,"CA") for r in (180,186,195,213,219)),
                 "metal_site":((96,"ND1"),(98,"NE2"),(113,"ND1"),(113,"NE2"),(121,"ND1"),(124,"ND1"),
                              (127,"OD1"),(127,"OD2"),(163,"NE2")),
                 "cysteine_site":tuple((r,"OG" if r==195 and name=="SOD3_C195S_mature" else "SG")
                                       for r in (45,107,189,190,195,219))}
    expected_ids = {("core_backbone",k) for k in common}
    expected_ids.update((s,(c,r,a)) for s,sites in secondary.items() for c in "ABCD" for r,a in sites)
    if expected_ids!=identities:
        raise ValueError("incomplete or unexpected secondary selection")
    return len(common)


def audit(packages):
    sites = pdb_sites()
    fasta = "".join(read_pinned("P08294.fasta").splitlines()[1:])[18:]
    selections = HERE/"solvated-panel/atom-selections.tsv"
    with selections.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    restarts = json.loads((HERE/"solvated-panel/solvent-relaxation.json").read_bytes())
    records = {}
    for name, variants in PANEL.items():
        base = packages/name
        manifest = json.loads((base/"build.json").read_bytes())
        hashes = {f:digest(base/f) for f in ("system.prmtop","system.inpcrd","solvent-relaxed.inpcrd")}
        if (any(hashes[f]!=manifest["files_sha256"][f] for f in ("system.inpcrd","system.prmtop"))
                or hashes["solvent-relaxed.inpcrd"]!=restarts[name]["restart_sha256"]):
            raise ValueError("serialized package hash differs from the archived calculation")
        atoms, residues, boundaries = topology(base/"system.prmtop")
        protein = [list(group) for is_protein, group in itertools.groupby(range(len(residues)),
                   key=lambda j: residues[j] in AA) if is_protein]
        metals = [j for j,r in enumerate(residues) if r in ("CU1","ZN")]
        if [len(g) for g in protein]!=[222]*4 or len(metals)!=8:
            raise ValueError("unexpected contiguous protein segments or metal count")
        count = max(boundaries[j+1]-1 for j in metals+list(itertools.chain.from_iterable(protein)))
        coords = coordinate_prefix(base/"system.inpcrd", len(atoms), count)
        relaxed = coordinate_prefix(base/"solvent-relaxed.inpcrd", len(atoms), count)
        if not np.allclose(coords, relaxed, rtol=0, atol=1.e-6):
            raise ValueError("solvent relaxation moved the solute")
        expected = list(fasta)
        for pos,(old,new) in variants.items():
            if expected[pos-1]!=old:
                raise ValueError("variant and precursor sequence disagree")
            expected[pos-1] = new
        found = {}
        order = []
        deviations = []
        for segment in protein:
            if [AA[residues[j]] for j in segment]!=expected:
                raise ValueError("raw Amber residue sequence differs from the design")
            mapping = {(r,atoms[i-1]):i for r,j in enumerate(segment,1) for i in range(boundaries[j],boundaries[j+1])}
            anchors = (75,120,170)
            matches = [c for c in "ABCD" if all(np.linalg.norm(coords[mapping[r,"CA"]-1]-sites[c,r,"CA"])<1.e-5 for r in anchors)]
            if len(matches)!=1 or matches[0] in order:
                raise ValueError("raw coordinates do not uniquely identify the deposited chain")
            chain = matches[0]
            order.append(chain)
            for r in anchors:
                deviations.append(np.linalg.norm(coords[mapping[r,"CA"]-1]-sites[chain,r,"CA"]))
            found.update({(chain,*key):value for key,value in mapping.items()})
        for j in metals:
            i = boundaries[j]
            atom = atoms[i-1]
            pos = {"CU":225,"ZN":226}[atom]
            matches = [c for c in "ABCD" if np.linalg.norm(coords[i-1]-sites[c,pos,atom])<1.e-5]
            if len(matches)!=1 or (matches[0],pos,atom) in found:
                raise ValueError("metal identity or location differs from 2JLP")
            found[matches[0],pos,atom] = i
        records[name] = {"files_sha256":hashes, "raw_amber_protein_chain_order":order,
                         "mature_sequence_sha256":sha("".join(expected).encode()), "residues_per_chain":222,
                         "max_anchor_displacement_A":float(max(deviations)), "verified_metal_indices":len(metals),
                         "common_backbone_atoms":confirm_selection(rows,name,found), "selection_rows":len(rows)}
    return {"selection_file_sha256":digest(selections), "cases":records}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packages", type=Path)
    print(json.dumps(audit(parser.parse_args().packages), indent=2, allow_nan=False))
