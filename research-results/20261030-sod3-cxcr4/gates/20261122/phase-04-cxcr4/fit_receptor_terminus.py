"""Fit intact 2N55 N-terminal conformers at Lys25 in the active complex frame."""

import io
from pathlib import Path

import numpy as np
import openmm as mm
import pdbfixer
from openmm import app, unit
from scipy.spatial import cKDTree

from audit_gi_domain import dihedral

from audit_models import THREE, check
from build_gi_domain import local_frame, omega
from build_scaffold import digest


def rank_conformers(donor, fixed, sequence):
    chain, = (c for c in donor.topology.chains() if c.id == "B")
    atoms = [(int(a.residue.id)-200, a.name, a.index) for a in chain.atoms()
             if a.element.symbol != "H" and 201 <= int(a.residue.id) <= 225]
    check(all(THREE[r.name] == sequence[int(r.id)-201] for r in chain.residues()
              if 201 <= int(r.id) <= 225), "NMR receptor numbering or identity")
    target = {(i, a): p for (ch, i, a), p in fixed.items() if ch == "A"}
    _, frame = local_frame(target, 25, ("N", "CA", "C"))
    dest = target[25, "N"]
    axis = target[25, "CA"]-dest
    axis /= np.linalg.norm(axis)
    env = cKDTree([p for k, p in fixed.items() if k != ("A",25,"N") and p[2] > 0])

    results = []
    for model in range(donor.getNumFrames()):
        coords = donor.getPositions(asNumpy=True, frame=model).value_in_unit(unit.angstrom)
        source = {(i, a): coords[j] for i, a, j in atoms}
        _, basis = local_frame(source, 25, ("N", "CA", "C"))
        keys = [k for k in source if k[0] < 25]
        base = np.array([(source[k]-source[25, "N"]) @ basis @ frame.T for k in keys])
        axial = (base @ axis)[:, None]*axis
        radial = base-axial
        best = None
        for degrees in range(-180, 180, 5):
            theta = np.radians(degrees)
            points = dest+axial+np.cos(theta)*radial+np.sin(theta)*np.cross(axis, radial)
            phi = dihedral(points[keys.index((24, "C"))], dest, target[25, "CA"], target[25, "C"])
            if not -175 <= phi <= -40:
                continue
            ca, carbon = (points[keys.index((24, a))] for a in ("CA", "C"))
            hinge = carbon-ca
            hinge /= np.linalg.norm(hinge)
            along = ((points-ca) @ hinge)[:, None]*hinge
            across = points-ca-along
            carbonyl = [keys.index((24, a)) for a in ("C", "O")]
            for twist in range(-80, 81, 10):
                rad = np.radians(twist)
                trial = ca+along+np.cos(rad)*across+np.sin(rad)*np.cross(hinge, across)
                trial[carbonyl] = points[carbonyl]
                if trial[:, 2].min() < 10:
                    continue
                distance = env.query(trial)[0]
                # Exempt only the new C24--N25 bond.
                to_n = np.linalg.norm(trial-dest, axis=1)
                to_n[carbonyl[0]] = np.inf
                score = float(np.sum(np.maximum(0., 2.65-np.minimum(distance, to_n))**2))
                candidate = (score, abs(twist)+abs(degrees), degrees, twist)
                if best is None or candidate < best[0]:
                    best = candidate, dict(zip(keys, trial))
        if best:
            (score, _, rotation, twist), placed = best
            results.append((score, model+1, rotation, twist, placed))
    return sorted(results, key=lambda r: r[:2])


def relax(placed, fixed, sequence):
    names = {aa: name for name, aa in THREE.items()}
    local = placed | {(i, a): p for (ch, i, a), p in fixed.items() if ch == "A" and 25 <= i <= 26}
    # Complete the fixed GLU26 cap so the force field can distinguish backbone C--O
    # from side-chain C--O by external bonds throughout the mobile peptide.
    c = local[26, "C"]
    axis = c-local[26, "CA"]
    axis /= np.linalg.norm(axis)
    co = local[26, "O"]-c
    local[26, "OXT"] = c + 2*axis*np.dot(axis, co)-co
    lines = []
    for j, ((i, a), p) in enumerate(sorted(local.items()), 1):
        coord = "".join(f"{v:8.3f}" for v in p)
        lines.append(f"ATOM  {j:5d}  {a:<3} {names[sequence[i-1]]} A{i:4d}    {coord}  1.00  0.00          {a[0]:>2}")
    pdb = app.PDBFile(io.StringIO("\n".join([*lines, "TER", "END"])))
    keys = [(int(a.residue.id), a.name) for a in pdb.topology.atoms()]
    ids = {k: j for j, k in enumerate(keys)}
    initial = np.array([local[k] for k in keys])/10
    soft = Path(pdbfixer.__file__).with_name("soft.xml")
    check(digest(soft.read_bytes()) == "f3255082d46c050cb8163af73f11396091e8032d548183376d6e2c02664f7789",
          "PDBFixer bonded geometry source checksum differs")
    system = app.ForceField(str(soft)).createSystem(pdb.topology, removeCMMotion=False)
    mobile = {ids[k] for k in placed}
    for j in range(len(keys)):
        if j not in mobile:
            system.setParticleMass(j, 0)
    for f in system.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for j in range(f.getNumBonds()):
                a, b, length, k = f.getBondParameters(j)
                peptide = keys[a][0] != keys[b][0]
                f.setBondParameters(j, a, b, length, (220 if peptide else 120)*k)
        elif isinstance(f, mm.HarmonicAngleForce):
            for j in range(f.getNumAngles()):
                a, b, c, theta, k = f.getAngleParameters(j)
                f.setAngleParameters(j, a, b, c, theta, 420*k)
    old_id, = (j for j, f in enumerate(system.getForces()) if isinstance(f, mm.CustomNonbondedForce))
    old = system.getForce(old_id)
    repulsion = mm.CustomNonbondedForce("strength*max(0,0.265-r)^2")
    repulsion.addGlobalParameter("strength", 500.)
    repulsion.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
    repulsion.setCutoffDistance(.30)
    for j in range(old.getNumExclusions()):
        repulsion.addExclusion(*old.getExclusionParticles(j))
    system.removeForce(old_id)
    env = np.array([p/10 for (ch, i, _), p in fixed.items() if (ch != "A" or i > 26) and
                    p[2] > 0 and np.min(np.sum((initial-p/10)**2, axis=1)) < 1.2**2])
    for _ in env:
        system.addParticle(0)
    for _ in range(system.getNumParticles()):
        repulsion.addParticle([])
    repulsion.addInteractionGroup(mobile, set(range(system.getNumParticles())) - {ids[26, "OXT"]})
    system.addForce(repulsion)
    tether = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for key in ("k", "x0", "y0", "z0"):
        tether.addPerParticleParameter(key)
    torsion = mm.CustomTorsionForce("k*(1-cos(theta-ref))")
    torsion.addPerTorsionParameter("k")
    torsion.addPerTorsionParameter("ref")
    def restrain(atom_keys, stiffness, angle=None):
        indices = [ids[k] for k in atom_keys]
        torsion.addTorsion(*indices, [stiffness, omega(initial[indices]) if angle is None else angle])
    for i in range(1, 25):
        for a in ("N", "CA", "C", "O"):
            j = ids[i, a]
            tether.addParticle(j, [400., *initial[j]])
        if (i, "CB") in ids:
            restrain([(i, a) for a in ("N", "C", "CA", "CB")], 400)
        if sequence[i-1] in "IT":
            arm = "OG1" if sequence[i-1] == "T" else "CG1"
            restrain([(i, a) for a in ("CA", arm, "CB", "CG2")], 400)
        restrain([(i, "CA"), (i, "C"), (i+1, "N"), (i+1, "CA")], 5000, np.pi)
        restrain([(i, "O"), (i, "C"), (i+1, "N"), (i+1, "CA")], 700, 0.)
    system.addForce(tether)
    system.addForce(torsion)
    context = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(np.vstack([initial, env]))
    for strength in (500., 4000., 16000., 60000.):
        context.setParameter("strength", strength)
        mm.LocalEnergyMinimizer.minimize(context, .5, 2000)
    xyz = context.getState(positions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    return {k: xyz[ids[k]] for k in placed}
