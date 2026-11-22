"""Rebuild the explicitly missing Gi partner atoms in all eight Phase 4 models."""

import argparse
import io
import json
import tarfile
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openmm import app

from audit_gi_domain import dihedral
from audit_models import audit_scaffold, positions, rows
from audit_partner_atoms import FF_XML, SEQUENCE_PINS, audit, measure
from build_gi_domain import local_frame
from build_scaffold import CIF_SHA, HERE, digest, panel, pinned, require

PARENT_MANIFEST = "5155d73840b0e0f2c7d086de9853b09f5f46fcafc5519d72d993416b383b5689"
TRUE_END = ("C", 354)
REFERENCE = "CXCR4_reference-41001"


def repaired_sites():
    sites = {(r["auth_chain"], int(r["pdb_pos"])): set(r["reported_missing_atoms"].split(","))
             for r in rows(HERE / "scaffold/deposition-map.tsv") if r["reported_missing_atoms"]}
    require(all(ch in "BCG" for ch, _ in sites) and sum(map(len, sites.values())) == 38,
            "unexpected deposition repair inventory")
    sites[TRUE_END].add("OXT")
    return sites


def candidates(site, missing, observed, names, nearby):
    backbone = "C" in missing
    # Origin at the covalent attachment point keeps the new bond at the donor length.
    anchors = ("N", "CA", "CB") if backbone else ("CA", "CB", "N")
    dest, frame = local_frame(observed, site, anchors)
    for donor, name in names.items():
        if donor[0] not in "BCG" or name != names[site] or donor == site:
            continue
        needed = (missing - {"OXT"}) | set(anchors) | {"C", "O"}
        if any((donor, a) not in observed for a in needed):
            continue
        origin, basis = local_frame(observed, donor, anchors)
        rotation = basis @ frame.T
        def place(point):
            return (point-origin) @ rotation + dest
        graft = {(*site, a): place(observed[donor, a]) for a in sorted(missing - {"OXT"})}
        if "OXT" in missing:
            c, o = graft[*site, "C"], graft[*site, "O"]
            axis = c - dest
            axis /= np.linalg.norm(axis)
            # Reflect the carbonyl direction about CA--C in its own plane.
            graft[*site, "OXT"] = c + 2*np.dot(o-c, axis)*axis - (o-c)
        donor_points, fixed_points = [], []
        for offset, atoms in ((0, ("N", "CA", "CB", "C", "O")), (-1, ("C", "O")), (1, ("N", "CA"))):
            for a in atoms:
                dk, tk = ((donor[0], donor[1]+offset), a), ((site[0], site[1]+offset), a)
                if dk in observed and tk in observed:
                    donor_points.append(place(observed[dk]))
                    fixed_points.append(observed[tk])
        error = np.mean(np.sum((np.array(donor_points)-fixed_points)**2, axis=1))
        distances = np.linalg.norm(np.array(list(graft.values()))[:, None] - nearby, axis=2)
        if distances.min() >= 2.202:
            overlap = np.sum(np.maximum(0, 3.10-distances)**2)
            yield (round(float(overlap), 8), round(float(error), 8), donor), graft


def reconstruct(scaffold, names, parent, sites):
    observed = {((ch, i), a): p for (ch, i, a), p in scaffold.items()}
    surroundings = parent.copy()
    patch, donors = {}, []
    for site, missing in sorted(sites.items()):
        center = surroundings[*site, "CA"]
        local = {k: v for k, v in surroundings.items() if np.max(abs(v-center)) <= 16}
        nearby = np.array([p for k, p in local.items() if k[:2] != site])
        chosen = None
        backbone_phis = []
        for score, graft in sorted(candidates(site, missing, observed, names, nearby), key=lambda item: item[0]):
            # Qualify candidates at exported PDB precision, including intramolecular contacts.
            graft = {k: np.round(p, 3) for k, p in graft.items()}
            try:
                measure(local | graft, graft, names)
            except ValueError:
                continue
            if chosen is None:
                chosen = score[-1], graft
            if "C" not in missing:
                break
            phi = dihedral(parent[site[0], site[1]-1, "C"], parent[*site, "N"],
                           parent[*site, "CA"], graft[*site, "C"])
            backbone_phis.append(float(phi))
        if chosen is None:
            raise ValueError(f"no qualifying {names[site]} donor at {site}")
        donor, graft = chosen
        patch.update(graft)
        surroundings.update(graft)
        record = {"chain": site[0], "position": site[1], "residue": names[site],
                  "atoms": sorted(missing), "donor_chain": donor[0], "donor_position": donor[1]}
        if backbone_phis:
            record.update(backbone_phi_deg=round(backbone_phis[0], 2),
                          qualified_backbone_placements=len(backbone_phis),
                          qualified_phi_range_deg=[round(min(backbone_phis), 2), round(max(backbone_phis), 2)])
        donors.append(record)
    return patch, donors


def assemble(parent, patch, names):
    additions = defaultdict(list)
    for (ch, i, a), point in sorted(patch.items()):
        xyz = "".join(f"{v:8.3f}" for v in point)
        additions[ch, i].append(f"ATOM         {a:<3s} {names[ch,i]} {ch}{i:4d}    {xyz}  1.00  0.00          {a[0]:>2s}")
    output = ["REMARK 950 MODELLED GI PARTNER ATOMS. SEE PARTNER-MANIFEST.JSON."]
    serials, count, previous = {}, 0, None
    for line in parent.splitlines():
        is_atom = line.startswith("ATOM  ")
        site = (line[21], int(line[22:26])) if is_atom else None
        if site != previous:
            for addition in additions.pop(previous, []):
                count += 1
                output.append(addition[:6]+f"{count:5d}"+addition[11:])
        if is_atom:
            count += 1
            serials[int(line[6:11])] = count
            line = line[:6]+f"{count:5d}"+line[11:]
        elif line.startswith("CONECT"):
            ids = [int(line[j:j+5]) for j in range(6, len(line), 5)]
            line = "CONECT"+"".join(f"{serials[j]:5d}" for j in ids)
        output.append(line)
        previous = site
    require(not additions, "repair site missing from parent")
    return "\n".join(output)+"\n"


def build(out):
    scaffold, names, _ = audit_scaffold(HERE / "scaffold")
    parents = json.loads(pinned((HERE / "gi-domain/gi-manifest.json").read_bytes(), PARENT_MANIFEST))["models"]
    constructs = panel(HERE / "sources")
    require(parents.keys() == {f"CXCR4_{c}-{s}" for c in constructs for s in (41001, 41002)}, "incomplete panel")
    sites = repaired_sites()
    wanted = {(*site, a) for site, atoms in sites.items() for a in atoms}
    manifest = {"schema_version": 1, "source_8k3z_sha256": CIF_SHA, "sequence_files_sha256": SEQUENCE_PINS,
                "parent_manifest_sha256": PARENT_MANIFEST, "amber_geometry_xml_sha256": digest(FF_XML.read_bytes()),
                "placement_parent": REFERENCE, "reported_missing_atoms": 38, "additional_terminal_atom": "C354 OXT",
                "models": {}}
    with tarfile.open(HERE / "gi-domain/complexes.tar.xz") as archive:
        def read_parent(label):
            raw = archive.extractfile(label+".pdb").read()
            return pinned(raw, parents[label]["sha256"])
        parent = app.PDBFile(io.StringIO(read_parent(REFERENCE)))
        patch, manifest["donors"] = reconstruct(scaffold, names, positions(parent), sites)
        for label in sorted(parents):
            text = read_parent(label)
            model = assemble(text, patch, names)
            construct = label.removeprefix("CXCR4_").split("-")[0]
            report = audit(text, model, wanted, constructs[construct], scaffold)
            (out / (label+".pdb")).write_text(model)
            manifest["models"][label] = {"parent_sha256": parents[label]["sha256"],
                                         "sha256": digest(model.encode("ascii")), **report}
    (out / "partner-manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dest = parser.parse_args().output
    if dest.exists():
        parser.error("output directory already exists")
    with TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp) / "models"
        staged.mkdir()
        build(staged)
        staged.rename(dest)
