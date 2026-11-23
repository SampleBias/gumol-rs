"""Complete the five mature chains on each matched Phase 4 coordinate model."""

import argparse
import gzip
import io
import json
import random
import tarfile
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openmm import app, unit

from audit_gi_domain import dihedral
from audit_models import THREE
from audit_partner_atoms import partner_references
from build_scaffold import HERE, digest, panel, pinned, require
from build_termini import ONE_TO_THREE, SEEDS, inventory, xyz
from grow_terminals import PlacementError, trial
from fit_receptor_terminus import rank_conformers, relax

PARENT_SHA = "5d124a91886cbe358c6f0eed5ebc01a00963804032ccaf5110795f408c67b599"
NMR_SHA = "2f9257ae84fb920694535201d8715bb15ed09fc9a536e3d75dc7e2c1548ddadb"
SEGMENTS = (("A", range(24, 0, -1)), ("D", range(63, 69)), ("B", range(2, 1, -1)),
            ("G", range(8, 1, -1)), ("G", range(64, 69)))


def targets(construct):
    receptor = panel(HERE / "sources")[construct]
    return {"A": (receptor, 1, len(receptor)),
            **{ch: (seq, start, end) for ch, (_, seq, start, end) in partner_references().items()}}


def torsions(atoms, i):
    n, ca, c, o = (atoms[i, a] for a in ("N", "CA", "C", "O"))
    phi = dihedral(atoms[i-1, "C"], n, ca, c)
    psi = dihedral(n, ca, c, atoms[i+1, "N"]) if (i+1, "N") in atoms else dihedral(n, ca, c, o)+180
    return float(phi), float((psi+180) % 360 - 180)


def backbone_library(sequences):
    raw = gzip.decompress((HERE / "sources/2N55.cif.gz").read_bytes())
    donor = app.PDBxFile(io.StringIO(pinned(raw, NMR_SHA)))
    local, empirical = defaultdict(list), defaultdict(list)
    for chain_id, donor_id, offset, sites in (("A", "B", 200, range(1, 26)), ("D", "A", 0, range(62, 69))):
        chain, = (c for c in donor.topology.chains() if c.id == donor_id)
        names = {int(r.id)-offset: r.name for r in chain.residues()}
        require(all(THREE[names[i]] == sequences[chain_id][0][i-1] for i in sites), "2N55 local identity mismatch")
        for model in range(donor.getNumFrames()):
            coords = donor.getPositions(asNumpy=True, frame=model).value_in_unit(unit.angstrom)
            atoms = {(int(a.residue.id)-offset, a.name): coords[a.index] for a in chain.atoms()}
            for i in sites:
                local[chain_id, i].append(torsions(atoms, i))
    core, _, _ = inventory((HERE / "scaffold/observed-complex.pdb").read_text())
    for residues in core.values():
        atoms = {(i, a): xyz(line) for i, entries in residues.items() for a, line in entries.items()}
        for i, entries in residues.items():
            if all(k in atoms for k in ((i-1, "C"), (i, "N"), (i, "CA"), (i, "C"), (i, "O"), (i+1, "N"))):
                empirical[entries["CA"][17:20]].append(torsions(atoms, i))
    return donor, (local, empirical)


def grow(ch, sites, sequence, end, core, pool, fixed, library, rng):
    local, empirical = library
    step = sites.step
    root = sites.start-step
    anchor = {a: xyz(line) for a, line in core[ch][root].items()}
    fixed_keys, fixed_xyz = zip(*fixed)
    fixed_xyz = np.array(fixed_xyz)
    def explore(depth, parent, torsion, previous):
        nonlocal trials
        pos = sites[depth]
        parent_pos = pos-step
        near = np.flatnonzero(np.max(abs(fixed_xyz-parent["CA"]), axis=1) < 16)
        neighbors = [(fixed_keys[j], fixed_xyz[j]) for j in near]
        for i, residue in previous.items():
            neighbors.extend(((ch, i, a), p) for a, p in residue.items())
        keys, points = zip(*neighbors)
        environment = np.array(points)
        bonded = keys.index((ch, parent_pos, "C" if step == 1 else "N"))
        name = ONE_TO_THREE[sequence[pos-1]]
        for _ in range(2048 if depth == 0 else 120):
            trials += 1
            if trials > 80000:
                raise ValueError(f"exhausted terminal growth at {ch}{pos}")
            preferred = local.get((ch, pos))
            phi, psi = rng.choice(preferred if preferred and rng.random() < .8 else empirical[name])
            root_t = torsion
            if root_t is None:
                parent_name = ONE_TO_THREE[sequence[parent_pos-1]]
                options = empirical[parent_name] + [(float(t), 0.) for t in range(-175, -39, 5)]
                root_t = rng.choice(options)[0]
            graft = trial(parent, root_t, step == 1, rng.choice(pool[name]), phi, psi, pos == end)
            if ch in "AD" and min(p[2] for p in graft.values()) < 10:
                continue
            if ch in "BG" and max(p[2] for p in graft.values()) > -10:
                continue
            delta = np.array(list(graft.values()))[:, None, :] - environment
            distances = np.einsum("ijk,ijk->ij", delta, delta)
            distances[list(graft).index("N" if step == 1 else "C"), bonded] = np.inf
            if distances.min() < 2.203**2:
                continue
            added = {**previous, pos: graft}
            if depth+1 == len(sites):
                return added
            result = explore(depth+1, graft, psi if step == 1 else phi, added)
            if result is not None:
                return result
        return None

    trials = 0
    first = None if step < 0 else dihedral(*(anchor[k] for k in ("N", "CA", "C", "O")))+180
    result = explore(0, anchor, first, {})
    if result is None:
        raise PlacementError(f"no screened placement at {ch}{sites.start}")
    return result


def gamma_end(core, fixed, pool, library, rng, seq):
    # G63 O came from the previous repair. Its rotation sets the G63--64 peptide plane.
    entries = core["G"][63].copy()
    ca, c, o = (xyz(entries[a]) for a in ("CA", "C", "O"))
    axis = (c-ca)/np.linalg.norm(c-ca)
    axial = axis*np.dot(o-c, axis)
    radial = o-c-axial
    key = ("G", 63, "O")
    others = np.array([p for k, p in fixed if k not in (key, ("G",63,"CA"), ("G",63,"C"))])
    for deg in [0] + [s*a for a in range(15, 181, 15) for s in (1, -1)]:
        theta = np.radians(deg)
        moved = np.round(c + axial + np.cos(theta)*radial + np.sin(theta)*np.cross(axis, radial), 3)
        if np.min(np.linalg.norm(others-moved, axis=1)) < 2.203:
            continue
        line = entries["O"]
        entries["O"] = line[:30]+"".join(f"{v:8.3f}" for v in moved)+line[54:]
        proposed = {**core, "G": {**core["G"], 63: entries}}
        env = [(k, moved if k == key else p) for k, p in fixed]
        try:
            added = grow("G", range(64, 69), seq, 68, proposed, pool, env, library, rng)
        except PlacementError:
            continue
        return added, moved, deg
    raise ValueError("no screened G63--64 peptide plane")


def assemble(parent, patch, seq, gamma_oxygen):
    core, _, _ = inventory(parent)
    ss = [s for s in parent.splitlines() if s.startswith("SSBOND")]
    lines = ["REMARK 950 MATURE WORKING MODEL. SEE MATURE-MANIFEST.JSON.", *ss]
    serials = {}
    for ch in "ABCDG":
        sequence, start, end = seq[ch]
        for i in range(start, end+1):
            if (ch, i) in patch:
                records = []
                for a, p in patch[ch, i].items():
                    coord = "".join(f"{x:8.3f}" for x in p)
                    records.append(f"ATOM         {a:<3s} {ONE_TO_THREE[sequence[i-1]]} {ch}{i:4d}    "
                                   f"{coord}  1.00  0.00          {a[0]:>2s}")
            else:
                records = core[ch][i].values()
            for line in records:
                if (ch, i, line[12:16].strip()) == ("G", 63, "O"):
                    line = line[:30]+"".join(f"{v:8.3f}" for v in gamma_oxygen)+line[54:]
                serial = len(serials)+1
                serials[ch, i, line[12:16].strip()] = serial
                lines.append(line[:6]+f"{serial:5d}"+line[11:])
        lines.append("TER")
    for s in ss:
        a, b = (serials[s[15], int(s[lo:lo+4]), "SG"] for lo in (17, 31))
        lines.append(f"CONECT{a:5d}{b:5d}")
    return "\n".join([*lines, "END", ""])


def build(out):
    from audit_mature_complexes import audit, check_receptor_fit
    parents = json.loads(pinned((HERE/"partner-atoms/partner-manifest.json").read_bytes(), PARENT_SHA))["models"]
    sequence = targets("reference")
    donor, library = backbone_library(sequence)
    _, pool, _ = inventory((HERE/"scaffold/observed-complex.pdb").read_text())
    constructs = panel(HERE/"sources")
    manifest = {"schema_version": 1, "parent_manifest_sha256": PARENT_SHA, "nmr_source_sha256": NMR_SHA,
                "removed_parent_residue": "C1 MET", "models": {}}
    with tarfile.open(HERE/"partner-atoms/complexes.tar.xz") as archive:
        def read(label):
            return pinned(archive.extractfile(label+".pdb").read(), parents[label]["sha256"])
        ref = read("CXCR4_reference-41001")
        core, _, fixed = inventory(ref)
        fixed = [(k, p) for k, p in fixed if k[:2] != ("C", 1)]
        rng = random.Random(41001)
        patch = {}
        for ch, sites in SEGMENTS:
            if ch == "A":
                surrounding = dict(fixed)
                rejected = {}
                for score, nmr_model, nmr_rotation, nmr_twist, placed in rank_conformers(donor, surrounding, sequence[ch][0]):
                    fitted = relax(placed, surrounding, sequence[ch][0])
                    try:
                        check_receptor_fit(fitted, surrounding, sequence[ch][0])
                    except ValueError as error:
                        rejected[nmr_model] = str(error)
                        continue
                    break
                else:
                    raise ValueError(f"no qualifying NMR starting conformation: {rejected}")
                fragment = {i: {a: p for (j, a), p in fitted.items() if i == j} for i in sites}
            elif ch == "G" and sites.start == 64:
                fragment, gamma_oxygen, rotation = gamma_end(core, fixed, pool, library, rng, sequence[ch][0])
            else:
                fragment = grow(ch, sites, sequence[ch][0], sequence[ch][2], core, pool, fixed, library, rng)
            for i, atoms in fragment.items():
                patch[ch, i] = atoms
                fixed.extend(((ch, i, a), p) for a, p in atoms.items())
        for seed in SEEDS:
            for construct in constructs:
                label = f"CXCR4_{construct}-{seed}"
                parent = read(label)
                seq = targets(construct)
                text = assemble(parent, patch, seq, gamma_oxygen)
                metrics = audit(text, parent, seq)
                (out/(label+".pdb")).write_text(text)
                manifest["models"][label] = {"sha256": digest(text.encode()), "parent_sha256": parents[label]["sha256"],
                                             "rejected_nmr_models": rejected, "G63_oxygen_rotation_deg": rotation, "receptor_nmr_model": nmr_model, "receptor_anchor_rotation_deg": nmr_rotation, "receptor_M24_rotation_deg": nmr_twist, "initial_overlap_score_A2": round(score, 4), **metrics}
    (out/"mature-manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dest = parser.parse_args().output
    if dest.exists():
        parser.error("output directory already exists")
    with TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp)/"models"
        staged.mkdir()
        build(staged)
        staged.rename(dest)
