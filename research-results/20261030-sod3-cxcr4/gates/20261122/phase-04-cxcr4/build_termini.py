"""Assemble matched heavy-atom CXCR4 terminal hypotheses on the observed scaffold."""

import argparse
import json
import random
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from build_scaffold import BACKBONE, HERE, digest, panel, require, unit

# Reuse the trans-peptide construction and overlap screen used for Phase 3.
sys.path.insert(0, str(HERE.parents[1] / "20261108/phase-03-sod3"))
from audit_prepared_model import ONE_TO_THREE, SIDECHAINS
from grow_terminals import LIMIT, PlacementError, grow_chain, templates, xyz

SEEDS = (41001, 41002)


def inventory(scaffold):
    core = {}
    for line in scaffold.splitlines():
        if line.startswith("ATOM  "):
            chain, pos, name = line[21], int(line[22:26]), line[12:16].strip()
            core.setdefault(chain, {}).setdefault(pos, {})[name] = line
    donors = {}
    for ch, residues in core.items():
        complete = {}
        for i, atoms in residues.items():
            rname = next(iter(atoms.values()))[17:20]
            if atoms.keys() == set(BACKBONE) | set(SIDECHAINS[rname].split()):
                complete[i] = atoms
        donors[ch] = complete
    obstacles = [((ch, i, a), xyz(line)) for ch, residues in core.items()
                 for i, atoms in residues.items() for a, line in atoms.items()]
    return core, templates(donors), obstacles


def sidechain(reference, site, name, pool, obstacles, rng):
    parent = reference[site]
    x = unit(parent["N"] - parent["CA"])
    z = unit(np.cross(x, parent["C"] - parent["CA"]))
    frame = np.column_stack([x, np.cross(z, x), z])
    env = np.array([p for ident, p in obstacles if ident[:2] != ("A", site)
                    and np.linalg.norm(p - parent["CA"]) < 16])
    donors = pool[name].copy()
    rng.shuffle(donors)
    for local, *_ in donors:
        side = {a: parent["CA"] + frame @ local[a] for a in SIDECHAINS[name].split()}
        delta = np.array(list(side.values()))[:, None, :] - env
        if np.min(np.einsum("ijk,ijk->ij", delta, delta)) >= (LIMIT + .002)**2:
            return {**{a: parent[a] for a in BACKBONE}, **side}
    raise PlacementError(f"no compatible side chain for {name} at {site}")


def matched_ends(core, pool, fixed, targets, seed):
    rng = random.Random(seed)
    sequence = targets["reference"]
    for attempt in range(1, 65):
        obstacles = fixed.copy()
        try:
            reference = grow_chain(core, obstacles, "A", sequence, range(321, len(sequence) + 1), pool, rng,
                                   allowed=lambda pts: all(p[2] <= -10 for p in pts.values()))
            obstacles.extend((("A", pos, a), p) for pos, atoms in reference.items() for a, p in atoms.items())
            variants = {"reference": reference}
            truncated_end = len(targets["R334X"])
            truncated = {i: a for i, a in reference.items() if i <= truncated_end}
            old_c = truncated[truncated_end]["C"]
            oxt = old_c + 1.25 * unit(reference[truncated_end + 1]["N"] - old_c)
            around = [p for ident, p in obstacles if ident[0] != "A" or ident[1] < truncated_end]
            if np.min(np.linalg.norm(np.array(around) - oxt, axis=1)) < LIMIT + .002 or oxt[2] > -10:
                raise PlacementError("truncated carboxyl clashes or crosses central exclusion slab")
            truncated[truncated_end] = {**truncated[truncated_end], "OXT": oxt}
            variants["R334X"] = truncated
            for key in ("E343K", "E343D"):
                graft = sidechain(reference, 343, ONE_TO_THREE[targets[key][342]], pool, obstacles, rng)
                if any(p[2] > -10 for p in graft.values()):
                    raise PlacementError("side chain crosses central exclusion slab")
                variants[key] = {**reference, 343: graft}
            return variants, attempt
        except PlacementError:
            continue
    raise ValueError(f"no complete matched terminal set for seed {seed}")


def assemble(scaffold, core, ends, sequence, label):
    lines = [f"REMARK 950 {label}. CXCR4 TERMINAL HEAVY-ATOM HYPOTHESIS.",
             "REMARK 950 MODELLED A321-END. A1-24 AND PARTNER GAPS UNRESOLVED."]
    lines.extend(s for s in scaffold.splitlines() if s.startswith("SSBOND"))
    serials = {}
    for ch, residues in core.items():
        prev = None
        positions = range(min(residues), len(sequence) + 1) if ch == "A" else sorted(residues)
        for pos in positions:
            if prev is not None and pos != prev + 1:
                lines.append("TER")
            prev = pos
            records = residues.get(pos)
            if ch == "A" and pos in ends:
                rname = ONE_TO_THREE[sequence[pos - 1]]
                records = {}
                for name, p in ends[pos].items():
                    coord = "".join(f"{v:8.3f}" for v in p)
                    records[name] = f"ATOM      0  {name:<3s} {rname} A{pos:4d}    {coord}  1.00  0.00          {name[0]:>2s}"
            for name, line in records.items():
                serial = len(serials) + 1
                serials[ch, pos, name] = serial
                lines.append(line[:6] + f"{serial:5d}" + line[11:])
        lines.append("TER")
    for line in scaffold.splitlines():
        if line.startswith("SSBOND"):
            ch = line[15]
            a, b = int(line[17:21]), int(line[31:35])
            lines.append(f"CONECT{serials[ch, a, 'SG']:5d}{serials[ch, b, 'SG']:5d}")
    return "\n".join([*lines, "END", ""])


def build(out):
    targets = panel(HERE / "sources")
    path = HERE / "scaffold/observed-complex.pdb"
    scaffold = path.read_text()
    manifest = json.loads((path.parent / "manifest.json").read_text())
    require(digest(path.read_bytes()) == manifest["artifacts_sha256"][path.name], "scaffold checksum mismatch")
    core, pool, fixed = inventory(scaffold)
    models = {}
    for seed in SEEDS:
        variants, attempt = matched_ends(core, pool, fixed, targets, seed)
        for name, ends in variants.items():
            label = f"CXCR4_{name}-{seed}"
            pdb = assemble(scaffold, core, ends, targets[name], label).encode("ascii")
            (out / (label + ".pdb")).write_bytes(pdb)
            models[label] = {"sha256": digest(pdb), "seed": seed, "matched_set_attempt": attempt,
                             "modeled_residues": len(ends), "modeled_heavy_atoms": sum(map(len, ends.values()))}
    report = {"schema_version": 1, "scaffold_sha256": digest(path.read_bytes()), "models": models}
    (out / "terminal-manifest.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for eight PDB files and the manifest")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output directory already exists")
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        staged = Path(tmp) / "models"
        staged.mkdir()
        build(staged)
        staged.rename(args.output)
