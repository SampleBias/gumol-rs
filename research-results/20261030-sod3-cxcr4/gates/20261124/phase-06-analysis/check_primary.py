"""Read the four retained E343D frames and the mapped panels with a separate decoder and fit."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import struct
import tarfile

import numpy as np

HERE = Path(__file__).resolve().parent
GATES = HERE.parents[1]
MEM = GATES / "20261122/phase-04-cxcr4/membranes"
SOD = GATES / "20261108/phase-03-sod3/solvated-panel"
CLOSE = json.loads((HERE.parent/"phase-05-recovery/local-closeout.json").read_bytes())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))


def panel_maps():
    panel = json.loads((MEM/"panel-readback.json").read_bytes())
    tm = rows((MEM.parent/"scaffold/tm-backbone.tsv").read_bytes())
    keys = [("A", r["chain_A_auth_pos"], r["atom"]) for r in tm]
    assert len(keys) == len(set(keys)) == 592
    maps = {}
    for filename, pin in panel["archives"].items():
        data = (MEM/filename).read_bytes()
        assert sha(data) == pin
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:xz") as archive:
            for start in (41001,41002):
                name = f"CXCR4_{Path(filename).name.split('.')[0]}-{start}"
                records = rows(archive.extractfile(f"{name}/solute-atoms.tsv").read())
                atom_map = {(r["chain"],r["author_residue"],r["atom"]):int(r["amber_index"]) for r in records}
                assert len(atom_map) == len(records)
                indices = [atom_map[k] for k in keys]
                selection = archive.extractfile(f"{name}/tm-amber-indices.txt").read()
                assert len(set(indices)) == 592 and indices == list(map(int, selection.split()))
                maps[name] = {"count":len(indices), "selection_sha256":sha(selection)}
                if name == "CXCR4_E343D-41002":
                    comparator_indices = np.array(indices)-1

    source = (SOD/"atom-selections.tsv").read_bytes()
    previous = json.loads((SOD/"endpoint-readback.json").read_bytes())
    assert sha(source) == previous["selection_file_sha256"]
    core = [r for r in rows(source) if r["selection"] == "core_backbone"]
    assert len({(r["chain"],r["mature_or_hetero"],r["atom"]) for r in core}) == len(core) == 2624
    for name, case in previous["cases"].items():
        indices = [int(r[name]) for r in core]
        count = len(set(indices))
        current = CLOSE["sod3_static"]["cases"][name]
        assert count == case["common_backbone_atoms"] == 2624 and min(indices) >= 1 and max(indices) <= current["atoms"]
        pin = sha("".join(f"{i}\n" for i in indices).encode())
        assert pin == current["selection_sha256"]
        maps[name] = {"count":count,"selection_sha256":pin}
    return maps, comparator_indices


def read_control(path, indices):
    # These retained controls each contain exactly one single-precision frame with velocities.
    data = path.read_bytes()
    assert struct.unpack_from(">3i", data) == (1993,13,12) and data[12:24] == b"GMX_trn_file"
    fields = struct.unpack_from(">13i", data, 24)
    atoms, step, _ = fields[-3:]
    assert atoms == 266962 and fields[:10] == (0,0,36,0,0,0,0,12*atoms,12*atoms,0)
    assert len(data) == 84+36+24*atoms
    ps, _ = struct.unpack_from(">ff",data,76)
    xyz = np.frombuffer(data,dtype=">f4",count=atoms*3,offset=120).reshape(atoms,3)
    return sha(data), step, ps, xyz[indices].astype(np.float64)*10


def reference_rmsd(first, moving):
    target = first - first.mean(axis=0)
    mobile = moving - moving.mean(axis=0)
    u, _, vt = np.linalg.svd(mobile.T @ target)
    u[:, -1] *= np.linalg.det(u @ vt)
    return float(np.sqrt(np.square(mobile @ u @ vt - target).sum()/len(first)))


def check(backup_parent, reports):
    maps, indices = panel_maps()
    results = {}
    for condition in ("physiologic","thermal"):
        result = json.loads((reports/f"{condition}.json").read_bytes())
        assert result["terminal_record_sha256"] == CLOSE["transfers"][condition]["terminal_record_sha256"]
        assert result["screen_eligible"] is False and result["reference_step"] == 2
        assert result["model"]["inputs_sha256"]["selections"] == maps["CXCR4_E343D-41002"]["selection_sha256"]
        assert len(result["measurements"]["frames"]) == 2
        frames = []
        for i, sample in enumerate(result["measurements"]["frames"], 1):
            part = backup_parent/condition/f"segment-{i}"
            pin, step, time, coords = read_control(part/"segment.trr", indices)
            assert pin == result["segments"][i-1]["segment.trr"] and step == i*2 == sample["step"] and time == sample["time_ps"]
            if i == 1:
                first = coords
            ref = reference_rmsd(first, coords)
            err = abs(ref-sample["rmsd_angstrom"])
            assert np.isfinite(err) and err <= 0.01 and (i == 1 or ref > 0.01)
            frames.append({"step":step, "time_ps":time, "native_angstrom":sample["rmsd_angstrom"],
                           "reference_angstrom":ref, "absolute_error_angstrom":err, "trr_sha256":pin})
        results[condition] = {"frames":frames,"terminal_sha256":result["terminal_record_sha256"],
                              "implementation_sha256":result["implementation_sha256"]}
    return {"schema_version":1,"numpy":np.__version__,"mapping_checks":maps,"engineering_cases":results,
            "reference_code_sha256":sha(Path(__file__).read_bytes()),"production_replicas":0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backup_parent", type=Path)
    parser.add_argument("report_directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.backup_parent, args.report_directory), indent=2, allow_nan=False))
