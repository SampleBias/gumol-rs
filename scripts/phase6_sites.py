"""Resolve the secondary protocol's chain/residue/atom identities on each archived study topology."""
import csv
import io
import json
from pathlib import Path
import tarfile

from study_attempt import digest, require, sha

ROOT = Path(__file__).resolve().parents[1]
GATES = ROOT / "research-results/20261030-sod3-cxcr4/gates"
MEM = GATES / "20261122/phase-04-cxcr4/membranes"
SOD = GATES / "20261108/phase-03-sod3/solvated-panel"
CLOSE = GATES / "20261124/phase-05-recovery/local-closeout.json"
PANEL = ROOT / "dev_archive/generated/phase-03-sod3/20261120-reduced"
PROTOCOL = ROOT / "docs/study-readiness/phase-06-secondary-protocol-v1.md"
MAPPINGS = GATES / "20261124/phase-06-analysis/secondary-reference.json"
MAPPINGS_SHA256 = "5f85cec4df372a4a24128160b27a81f540e38cffa74615bbf3fb37f8052c3670"


def archive_model(matrix_model):
    if matrix_model.startswith("SOD3_") and matrix_model != "SOD3_reference":
        return matrix_model + "_mature"
    return matrix_model


def reader_options(directory, mapping, secondary):
    args = []
    if mapping["anchors"]:
        path = directory / "anchors.json"
        path.write_text(json.dumps(mapping["anchors"]))
        args.extend(["--sod3-anchors", path])
    if secondary:
        path = directory / "sites.json"
        path.write_text(json.dumps(mapping["sites"]))
        args.extend(["--secondary", path])
    return args


def resolve(model, start=None, panel=None):
    anchors = None
    if model.startswith("CXCR4_"):
        require(start in (41001, 41002), "expected a Phase 4 coordinate start")
        panel_record = json.loads((MEM / "panel-readback.json").read_bytes())
        label = f"{model}-{start}"
        require(label in panel_record["models"], "unknown CXCR4 model")
        archive = MEM / (model.removeprefix("CXCR4_") + ".tar.xz")
        raw = archive.read_bytes()
        require(digest(raw) == panel_record["archives"][archive.name], "Phase 4 archive differs")
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:xz") as package:
            atom_bytes = package.extractfile(f"{label}/solute-atoms.tsv").read()
            pins = json.loads(package.extractfile(f"{label}/build.json").read())["files_sha256"]
            require(digest(atom_bytes) == pins["solute-atoms.tsv"], "CXCR4 atom map differs")
            selection = package.extractfile(f"{label}/tm-amber-indices.txt").read()
            require(digest(selection) == pins["tm-amber-indices.txt"], "CXCR4 selection differs")
        topology = pins["system.prmtop"]
        pos = "author_residue"
        chains = "A"
    else:
        close = json.loads(CLOSE.read_bytes())["sod3_static"]
        require(model in close["cases"] and start is None, "unknown SOD3 model or start")
        record = close["cases"][model]
        pin = json.loads((SOD / "solvent-relaxation.json").read_bytes())[model]["input_sha256"]["solute-atoms.tsv"]
        if panel is None:
            raw = MAPPINGS.read_bytes()
            require(digest(raw) == MAPPINGS_SHA256, "archived site mapping digest differs")
            archive = json.loads(raw)
            mapping = archive["mappings"][model]
            require(archive["protocol_sha256"] == sha(PROTOCOL) and mapping["model"] == model
                    and mapping["start"] is None and mapping["solute_map_sha256"] == pin
                    and mapping["topology_sha256"] == record["files_sha256"]["system.prmtop"]
                    and mapping["selection_sha256"] == record["selection_sha256"], "archived mapping inputs differ")
            return mapping
        atom_bytes = (panel / model / "solute-atoms.tsv").read_bytes()
        require(digest(atom_bytes) == pin, "SOD3 atom map differs")
        table = (SOD / "atom-selections.tsv").read_bytes()
        require(digest(table) == close["source_selection_sha256"], "SOD3 selection table differs")
        indices = [r[model] for r in csv.DictReader(table.decode().splitlines(), delimiter="\t") if r["selection"]=="core_backbone"]
        selection = ("\n".join(indices)+"\n").encode()
        require(digest(selection) == record["selection_sha256"], "SOD3 selection differs")
        topology = record["files_sha256"]["system.prmtop"]
        pos = "mature_or_hetero"
        chains = "ABCD"

    rows = list(csv.DictReader(atom_bytes.decode().splitlines(), delimiter="\t"))
    atoms = {(r["chain"], int(r[pos]), r["atom"]): int(r["amber_index"]) for r in rows}
    require(len(atoms) == len(rows) == len(set(atoms.values())), "ambiguous solute identities")
    distances, hbonds, surfaces = {}, {}, {}
    for c in chains:
        hbonds[f"{c}43_NH_{c}39_O"] = [atoms[c,43,"N"], atoms[c,43,"H"], atoms[c,39,"O"]]
    if chains == "A":
        distances["A97_CA_D1_CA"] = [atoms["A",97,"CA"], atoms["D",1,"CA"]]
        distances["A134_CA_C350_CA"] = [atoms["A",134,"CA"], atoms["C",350,"CA"]]
        surfaces["D1_NZ"] = atoms["D",1,"NZ"]
    else:
        anchors = {"a193_b101":[atoms["A",193,"CA"],atoms["B",101,"CA"]],
                   "d193_c157":[atoms["D",193,"CA"],atoms["C",157,"CA"]]}
        distances.update(anchors)
        for c in chains:
            surfaces[f"{c}89_ND2"] = atoms[c,89,"ND2"]
            for metal, ion, donors in (("CU",225,[(96,"ND1"),(98,"NE2"),(163,"NE2")]),
                                       ("ZN",226,[(113,"ND1"),(121,"ND1"),(124,"ND1"),(127,"OD1"),(127,"OD2")])):
                for residue, atom in donors:
                    distances[f"{c}_{metal}_{residue}_{atom}"] = [atoms[c,ion,metal], atoms[c,residue,atom]]
    sites = dict(distances=distances, hbonds=hbonds, surfaces=surfaces)
    return dict(model=model, start=start, topology_sha256=topology, selection_sha256=digest(selection),
                solute_map_sha256=digest(atom_bytes), sites=sites, anchors=anchors)
