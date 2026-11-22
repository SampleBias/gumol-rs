"""Reconstruct a working Giα helical domain in the fixed Phase 4 scaffold frame."""

import argparse
import gzip
import io
import json
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import openmm as mm
import pdbfixer
from openmm import app, unit

from audit_gi_domain import audit_assembly, measure, qualify
from audit_models import THREE, audit_scaffold, positions, rows
from build_scaffold import HERE, digest, panel, require

GAP = range(59, 180)
DOMAIN = range(64, 178)
STEMS = range(55, 184)
PINS = {"7L0Q": "8e865a4b6247b9b249536a043a9aae3dd91a92f9c6bfd8b2b357bd6b4c0f7919",
        "2GTP": "a6d63c8de5ec00eea6dc08567c00b9b2e78561769f7f5300f9ca0f3bc51e23d0"}


def donor(entry, chain, sequence):
    raw = gzip.decompress((HERE / "sources" / (entry + ".cif.gz")).read_bytes())
    require(digest(raw) == PINS[entry], f"source checksum mismatch for {entry}")
    pdb = app.PDBxFile(io.StringIO(raw.decode("ascii")))
    names = {int(r.id): r.name for r in pdb.topology.residues() if r.chain.id == chain and r.name in THREE}
    xyz = {(i, a): p for (ch, i, a), p in positions(pdb).items() if ch == chain and i in names}
    # Match actual author-numbered residues to the pinned target, including both hinge flanks.
    require(all(THREE[names[i]] == sequence[i] for i in STEMS if i in names), f"donor sequence mismatch in {entry}")
    return xyz, names


def fit(source, target, indices):
    mobile = np.array([source[i, "CA"] for i in indices])
    fixed = np.array([target[i, "CA"] for i in indices])
    u, _, vt = np.linalg.svd((mobile - mobile.mean(axis=0)).T @ (fixed - fixed.mean(axis=0)))
    u[:, -1] *= np.linalg.det(u @ vt)
    rot = u @ vt
    return rot, fixed.mean(axis=0) - mobile.mean(axis=0) @ rot


def local_frame(atoms, pos, names):
    first, origin, last = (atoms[pos, a] for a in names)
    axis = first-origin
    axis = axis / np.linalg.norm(axis)
    normal = np.cross(axis, last-origin)
    normal /= np.linalg.norm(normal)
    return origin, np.column_stack([axis, np.cross(normal, axis), normal])


def bridge(source, target, start, end, sequence):
    """Close a backbone between fixed flanks by rotating its phi/psi bonds."""
    keys = [(i, a) for i in range(start, end+1) for a in ("N", "CA", "C", "O")]
    pts = np.array([source[k] for k in keys])
    src, basis = local_frame(source, start, ("CA", "C", "O"))
    dest, axes = local_frame(target, start, ("CA", "C", "O"))
    pts = (pts-src) @ basis @ axes.T + dest
    goals = np.array([target[end, a] for a in ("N", "CA", "C")])
    tips = np.array([keys.index((end, a)) for a in ("N", "CA", "C")])
    bonds, limits = [], []
    for i in range(start+1, end+1):
        for a, b in [("N", "CA"), ("CA", "C")]:
            if (a == "N" and sequence[i] == "P") or (a == "CA" and i == end):
                continue
            first, last = keys.index((i, a)), keys.index((i, b))
            bonds.append((first, last))
            if a == "N" and sequence[i] != "G":
                phi = np.degrees(omega([source[i-1, "C"], source[i, "N"], source[i, "CA"], source[i, "C"]]))
                low, high = (35, 90) if phi > 0 else (-175, -40)
                limits.append(np.radians([low-phi, high-phi]))
            else:
                limits.append([-np.inf, np.inf])
    limits = np.array(limits)
    total = np.zeros(len(bonds))
    # Damped least squares distributes closure across the available torsions.
    for _ in range(600):
        diff = goals-pts[tips]
        if np.max(np.linalg.norm(diff, axis=1)) < .13:
            break
        columns = []
        for first, last in bonds:
            axis = pts[last]-pts[first]
            axis /= np.linalg.norm(axis)
            jac = np.cross(axis, pts[tips]-pts[last])
            jac[tips <= last] = 0
            columns.append(jac.ravel())
        jac = np.array(columns).T
        free = np.ones(len(bonds), dtype=bool)
        # A saturated phi cannot contribute an outward rotation to loop closure.
        for _active in range(len(bonds)):
            j = jac[:, free]
            correction = -.025*np.sin(total[free])
            step = correction + j.T @ np.linalg.solve(j @ j.T + np.eye(9)*.20, diff.ravel()-j @ correction)
            delta = np.zeros(len(bonds))
            delta[free] = step
            blocked = ((total <= limits[:, 0]+1e-7) & (delta < 0) |
                       (total >= limits[:, 1]-1e-7) & (delta > 0))
            if not np.any(blocked):
                break
            free[blocked] = False
        delta *= min(1, .22 / max(1e-10, np.max(np.abs(delta))))
        delta = np.clip(total+delta, limits[:, 0], limits[:, 1])-total
        total += delta
        for (first, last), theta in zip(bonds, delta):
            axis = pts[last]-pts[first]
            axis /= np.linalg.norm(axis)
            arm = pts[last+1:]-pts[last]
            axial = np.outer(arm @ axis, axis)
            pts[last+1:] = pts[last]+axial+(arm-axial)*np.cos(theta)+np.cross(axis, arm)*np.sin(theta)
    require(np.max(np.linalg.norm(goals-pts[tips], axis=1)) < .15, f"hinge closure failed {start}-{end}")
    return dict(zip(keys, pts))


def initial_model(scaffold, sequence):
    target = {(i, a): p for (ch, i, a), p in scaffold.items() if ch == "C"}
    open_state, open_names = donor("7L0Q", "A", sequence)
    hinge, _ = donor("2GTP", "B", sequence)
    fixed = [i for i in (*range(31, 53), *range(190, 321))
             if (i, "CA") in open_state and (i, "CA") in target and THREE[open_names[i]] == sequence[i]]
    rot, shift = fit(open_state, target, fixed)
    domain = {k: p @ rot + shift for k, p in open_state.items() if k[0] in DOMAIN}
    observed = {k: p for k, p in target.items() if k[0] in STEMS and k[0] not in GAP}
    coords = {**domain, **observed}
    for start, end in [(58, 70), (168, 180)]:
        backbone = bridge(hinge, coords, start, end, sequence)
        for i in range(start+1, end):
            source = domain if i in DOMAIN else hinge
            src, basis = local_frame(source, i, ("N", "CA", "C"))
            dest, axes = local_frame(backbone, i, ("N", "CA", "C"))
            coords.update({k: (p-src) @ basis @ axes.T + dest for k, p in source.items() if k[0] == i})
            coords.update({k: p for k, p in backbone.items() if k[0] == i})
    # This local force-field template requires a terminal oxygen on the fixed downstream anchor.
    end = STEMS[-1]
    vec = target[end+1, "N"] - target[end, "C"]
    coords[end, "OXT"] = target[end, "C"] + 1.25*vec/np.linalg.norm(vec)
    rms = np.sqrt(np.mean([np.sum((open_state[i, "CA"] @ rot + shift - target[i, "CA"])**2) for i in fixed]))
    return coords, domain, {"fit_CA_count": len(fixed), "fit_CA_RMSD_A": round(float(rms), 4)}


def pdb_lines(coords, sequence):
    names = {aa: name for name, aa in THREE.items()}
    for serial, ((i, atom), p) in enumerate(coords.items(), 1):
        xyz = "".join(f"{v:8.3f}" for v in p)
        yield f"ATOM  {serial:5d}  {atom:<3s} {names[sequence[i]]} C{i:4d}    {xyz}  1.00  0.00          {atom[0]:>2s}"


def omega(points):
    a, b, c, d = points
    v = c-b
    v = v / np.linalg.norm(v)
    n1, n2 = np.cross(b-a, v), np.cross(v, d-c)
    return np.arctan2(np.dot(np.cross(n1, n2), v), np.dot(n1, n2))


def relax(coords, scaffold, sequence):
    # PDBFixer's heavy-atom bonded geometry model needs a single, continuous local chain.
    local = dict(sorted(coords.items(), key=lambda kv: kv[0][0]))
    pdb = app.PDBFile(io.StringIO("\n".join([*pdb_lines(local, sequence), "TER", "END"])))
    keys = [(int(a.residue.id), a.name) for a in pdb.topology.atoms()]
    initial = np.array([local[k] for k in keys]) / 10
    soft = Path(pdbfixer.__file__).with_name("soft.xml")
    system = app.ForceField(str(soft)).createSystem(pdb.topology, removeCMMotion=False)
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a, b, length, k = force.getBondParameters(i)
                force.setBondParameters(i, a, b, length, 40*k)
        if isinstance(force, mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                a, b, c, angle, k = force.getAngleParameters(i)
                force.setAngleParameters(i, a, b, c, angle, 12*k)
    original = next(i for i, f in enumerate(system.getForces()) if isinstance(f, mm.CustomNonbondedForce))
    old = system.getForce(original)
    exclusions = [old.getExclusionParticles(i) for i in range(old.getNumExclusions())]
    system.removeForce(original)
    repulsion = mm.CustomNonbondedForce("0.5*120000*max(0,0.265-r)^2")
    repulsion.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
    repulsion.setCutoffDistance(.3)
    tethers = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for par in ("k", "x0", "y0", "z0"):
        tethers.addPerParticleParameter(par)
    mobile = set()
    for j, (pos, a) in enumerate(keys):
        if pos not in GAP:
            system.setParticleMass(j, 0)
        else:
            mobile.add(j)
            if 67 <= pos <= 172:
                strength = 3500 if a in ("CA", "N", "C", "O") else 300
                tethers.addParticle(j, [strength, *initial[j]])
        repulsion.addParticle([])
    for x, y in exclusions:
        repulsion.addExclusion(x, y)
    env = np.array([v for (ch, i, a), v in scaffold.items() if ch != "C" or i not in STEMS]) / 10
    # Keep the surrounding complex as fixed steric obstacles, including the other four chains.
    local_mobile = initial[sorted(mobile)]
    env = np.array([p for p in env if np.min(np.sum((local_mobile-p)**2, axis=1)) < 1.2**2])
    for _ in env:
        system.addParticle(0)
        repulsion.addParticle([])
    repulsion.addInteractionGroup(mobile, set(range(system.getNumParticles())))
    system.addForce(repulsion)
    system.addForce(tethers)
    index = {k:i for i, k in enumerate(keys)}
    torsions = mm.CustomTorsionForce("k*(1-cos(theta-reference))")
    torsions.addPerTorsionParameter("k")
    torsions.addPerTorsionParameter("reference")
    for pos in GAP:
        if sequence[pos] != "G":
            ids = [index[pos, a] for a in ("N", "C", "CA", "CB")]
            torsions.addTorsion(*ids, [160, omega(initial[ids])])
        if sequence[pos] in ("I", "T"):
            atoms = ("CA", "CG1", "CB", "CG2") if sequence[pos] == "I" else ("CA", "OG1", "CB", "CG2")
            ids = [index[pos, a] for a in atoms]
            torsions.addTorsion(*ids, [160, omega(initial[ids])])
    for i in (*range(59, 70), *range(169, 181)):
        ids = [index[k] for k in ((i-1, "C"), (i, "N"), (i, "CA"), (i, "C"))]
        torsions.addTorsion(*ids, [220, omega(initial[ids])])
    for i in range(58, 180):
        ids = [index[k] for k in [(i, "CA"), (i, "C"), (i+1, "N"), (i+1, "CA")]]
        ref = omega(initial[ids]) if i in range(64, 177) else np.pi
        torsions.addTorsion(*ids, [500, ref])
    system.addForce(torsions)
    integrator = mm.VerletIntegrator(.001)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(np.vstack([initial, env]))
    mm.LocalEnergyMinimizer.minimize(ctx, 1., 4000)
    xyz = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    return {k: p for k, p in zip(keys, xyz) if k[0] in GAP}


def assemble(parent, graft):
    """Insert residues across the single C58/C180 break and remap explicit PDB bonds."""
    lines = parent.splitlines()
    breaks = [i for i, line in enumerate(lines[1:-1], 1) if line == "TER" and
              lines[i-1][21:26] == "C  58" and lines[i+1][21:26] == "C 180"]
    require(len(breaks) == 1, "expected the C58/C180 break in the parent")
    insert_atoms = [line for line in graft.splitlines() if line.startswith("ATOM  ")]
    serials = {}
    output = ["REMARK 950 GI-ALPHA C59-179 MODELLED FROM 7L0Q AND 2GTP. SEE GI MODEL MANIFEST."]
    count = 0
    for i, line in enumerate(lines):
        if i == breaks[0]:
            for atom in insert_atoms:
                count += 1
                output.append(atom[:6]+f"{count:5d}"+atom[11:])
            continue
        if line.startswith("ATOM  "):
            count += 1
            serials[int(line[6:11])] = count
            line = line[:6]+f"{count:5d}"+line[11:]
        elif line.startswith("CONECT"):
            refs = [int(line[j:j+5]) for j in range(6, len(line), 5)]
            line = "CONECT"+"".join(f"{serials[j]:5d}" for j in refs)
        output.append(line)
    return "\n".join(output)+"\n"


def build(out):
    scaffold, _, _ = audit_scaffold(HERE / "scaffold")
    sequence = {int(r["pdb_pos"]):r["aa"] for r in rows(HERE / "scaffold/deposition-map.tsv") if r["auth_chain"] == "C"}
    coords, domain, fit_report = initial_model(scaffold, sequence)
    graft = relax(coords, scaffold, sequence)
    pdb = "\n".join(["REMARK 950 MODELLED GI-ALPHA INSERT 59-179. AUTHOR CHAIN C.", *pdb_lines(graft, sequence), "TER", "END", ""])
    geometry = measure(pdb, scaffold, sequence, domain)
    qualify(geometry)
    for key, value in geometry.items():
        if isinstance(value, list):
            geometry[key] = [round(v, 4) for v in value]
        elif isinstance(value, float):
            geometry[key] = round(value, 4)
    (out / "gi-insert.pdb").write_text(pdb)
    parents = json.loads((HERE / "terminal-manifest.json").read_bytes())["models"]
    expected = {f"CXCR4_{name}-{seed}" for name in panel(HERE / "sources") for seed in (41001, 41002)}
    require(parents.keys() == expected, "incomplete parent model panel")
    manifest = {"soft_xml_sha256": digest(Path(pdbfixer.__file__).with_name("soft.xml").read_bytes()), "schema_version": 1, "scope": "Static open-domain working coordinates", "donors_sha256": PINS,
                "scaffold_sha256": digest((HERE / "scaffold/observed-complex.pdb").read_bytes()),
                "insert_sha256": digest(pdb.encode("ascii")), "alignment": fit_report, "geometry": geometry, "models": {}}
    with tarfile.open(HERE / "terminal-models.tar.xz") as archive:
        for label, source in parents.items():
            raw = archive.extractfile("./"+label+".pdb").read()
            require(digest(raw) == source["sha256"], f"unexpected parent bytes for {label}")
            parent = raw.decode("ascii")
            model = assemble(parent, pdb)
            readback = audit_assembly(parent, model, pdb)
            (out / (label+".pdb")).write_text(model)
            manifest["models"][label] = {"parent_sha256": source["sha256"], "sha256": digest(model.encode("ascii")), **readback}
    (out / "gi-manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dest = parser.parse_args().output
    if dest.exists():
        parser.error("output directory already exists")
    with TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp) / "domain"
        staged.mkdir()
        build(staged)
        staged.rename(dest)
