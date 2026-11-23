"""Build a static Amber membrane input for one mature Phase 4 working model."""

import argparse
import gc
import io
import json
import random
import shutil
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import openmm as mm
import parmed
from openmm import app, unit

from audit_models import EXPECTED_SS, rows, topology
from build_scaffold import HERE, digest, pinned, require
from pack_membrane import pack

DATA = Path(app.__file__).parent / "data"
XML = ("amber14/protein.ff14SB.xml", "amber19/lipid21.xml", "amber14/tip3p.xml")
MATURE_SHA = "4c0ef9d1828d265e798b109cee56570295e23d2aef60425059414b36a81d7f18"
SOURCE_PINS = {
    "amber14/protein.ff14SB.xml": "d9f9779c09d67cd5f8bc657692f174ffab14c469dfd06d560ac1899fa7e976b8",
    "amber19/lipid21.xml": "4ed8dc7485a3df14f55e1d9d12fb2a99813495293ba07c2d910fe0f66185e23a",
    "amber14/tip3p.xml": "3f4b188dbcb6c02863230eaca231e927fb6bf3307ce947d8a50d0f46f6dd83d9",
    "POPC.pdb": "a35daa948562a67c142ea5ba38c1e18cc7a50bc1afc559338b2565d23fd38a29",
    "tip3p.pdb": "14fd37900d627c0e258d6086a14c6084e4bec1422e9d20fccfc83c3f814fd7ee",
    "hydrogens.xml": "413096cd3005ca5a638180e9cf623a8f6d574c81acf0e2c9d92b2bd26bb7658d"
}
IMPORT = """[input]
version = 1

[[systems]]
amber_prmtop = "system.prmtop"
amber_inpcrd = "system.inpcrd"
amber_cutoff = "10 A"
amber_coulomb = "pme"
amber_ewald_accuracy = 1e-8
amber_pme_spacing = "0.75 A"
amber_pme_order = 6
amber_dispersion_correction = true
amber_lj_energy_shift = false

[[simulations]]
nsteps = 0

[simulations.propagator]
type = "MolecularDynamics"
timestep = "1 fs"
integrator = {type = "VelocityVerlet"}
"""


def source_and_box(construct):
    directory = HERE/"mature"
    report = json.loads(pinned((directory/"mature-manifest.json").read_bytes(), MATURE_SHA))
    all_points, selected = [], {}
    with tarfile.open(directory/"complexes.tar.xz") as archive:
        for name, record in report["models"].items():
            raw = archive.extractfile(name+".pdb").read()
            pdb = app.PDBFile(io.StringIO(pinned(raw, record["sha256"])))
            pts = pdb.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
            all_points.append(pts)
            if name.rsplit("-", 1)[0] == f"CXCR4_{construct}":
                selected[name] = (pdb, record["sha256"])
    envelope = np.unique(np.vstack(all_points), axis=0)
    low, high = envelope.min(axis=0), envelope.max(axis=0)
    patch = app.PDBFile(str(DATA/"POPC.pdb"))
    tile = np.array(patch.topology.getUnitCellDimensions().value_in_unit(unit.angstrom))
    lateral = np.ceil((high-low+26.)[:2]/tile[:2])*tile[:2]
    box = np.array([*lateral, np.ceil(high[2]-low[2]+26.)])
    shift = (box-low-high)/2
    require(len(selected) == 2, "expected both starts for construct")
    return selected, envelope+shift, box, shift


def append_copies(top, residue, count, chain_id):
    chain = top.addChain(chain_id)
    atoms = list(residue.atoms())
    indices = {a: i for i, a in enumerate(atoms)}
    bonds = [(indices[a], indices[b]) for a, b in residue.internal_bonds()]
    for _ in range(count):
        copy = top.addResidue(residue.name, chain)
        new = [top.addAtom(a.name, a.element, copy) for a in atoms]
        for i, j in bonds:
            top.addBond(new[i], new[j])


def hydrogenate(pdb):
    topology(pdb)
    model = app.Modeller(pdb.topology, pdb.positions)
    variants = ["HIE" if r.name == "HIS" else None for r in model.topology.residues()]
    random.seed(41203)
    cpu = mm.Platform.getPlatformByName("CPU")
    cpu.setPropertyDefaultValue("Threads", "1")
    model.addHydrogens(pH=7.4, variants=variants, platform=cpu)
    return model


def prepare_protein(pdb, out):
    model = hydrogenate(pdb)
    prot = app.ForceField(XML[0])
    names = [t.name for t in prot.getMatchingTemplates(model.topology)]
    indices = {}
    with (out/"solute-atoms.tsv").open("w") as f:
        print("amber_index\tchain\tauthor_residue\tresidue\tatom\ttemplate", file=f)
        for a in model.topology.atoms():
            r = a.residue
            indices[r.chain.id, int(r.id), a.name] = a.index+1
            print(a.index+1, r.chain.id, r.id, r.name, a.name, names[r.index], file=f, sep="\t")
    for ch, i, j in EXPECTED_SS:
        for pos in (i, j):
            residue = list(model.topology.atoms())[indices[ch,pos,"SG"]-1].residue
            require(names[residue.index] == "CYX", "disulfide chemistry mismatch")
    tm = [indices["A", int(r["chain_A_auth_pos"]), r["atom"]] for r in rows(HERE/"scaffold/tm-backbone.tsv")]
    require(len(tm) == len(set(tm)) == 592, "transmembrane atom mapping differs")
    (out/"tm-amber-indices.txt").write_text("".join(f"{i}\n" for i in tm))
    dry = prot.createSystem(model.topology, removeCMMotion=False)
    nonbonded, = (f for f in dry.getForces() if isinstance(f, mm.NonbondedForce))
    charge = sum(nonbonded.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                 for i in range(dry.getNumParticles()))
    require(abs(charge-round(charge)) < 1e-5, "fractional protein charge")
    return model, round(charge)


def build(construct, out):
    for name, expected in SOURCE_PINS.items():
        require(digest((DATA/name).read_bytes()) == expected, f"OpenMM data checksum differs: {name}")
    selected, envelope, box, shift = source_and_box(construct)
    prepared = {}
    for label, (pdb, _) in selected.items():
        dest = out/label
        dest.mkdir()
        model, charge = prepare_protein(pdb, dest)
        pos = np.array(model.positions.value_in_unit(unit.angstrom))+shift
        require(np.all(pos.min(axis=0) > 10.) and np.all(box-pos.max(axis=0) > 10.), "protein image padding")
        prepared[label] = (model.topology, pos, charge)
    first, second = sorted(prepared)
    top, _, charge = prepared[first]
    require(prepared[second][2] == charge and (out/first/"solute-atoms.tsv").read_bytes() ==
            (out/second/"solute-atoms.tsv").read_bytes(), "starts differ in atom order or chemical state")
    def bond_indices(t):
        return {tuple(sorted((a.index,b.index))) for a,b in t.bonds()}
    require(bond_indices(top) == bond_indices(prepared[second][0]), "starts differ in connectivity")
    lip, lipid_xyz, water, water_xyz, na, cl, metrics = pack(DATA, envelope, box, shift, charge, 41204)
    nprotein = top.getNumAtoms()
    append_copies(top, lip, len(lipid_xyz), "L")
    append_copies(top, water, len(water_xyz), "W")
    for count, name, element in ((len(na), "NA", app.element.sodium), (len(cl), "CL", app.element.chlorine)):
        chain = top.addChain(name)
        for _ in range(count):
            top.addAtom(name, element, top.addResidue(name, chain))
    environment = np.vstack([lipid_xyz.reshape(-1, 3), water_xyz.reshape(-1, 3), na, cl])
    coords = np.vstack([prepared[first][1], environment])
    top.setUnitCellDimensions(mm.Vec3(*box)*unit.angstrom)
    ff = app.ForceField(*XML)
    system = ff.createSystem(top, nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                             constraints=None, rigidWater=False, removeCMMotion=False)
    require(system.getNumParticles() == len(coords), "particle count after packing")
    print(f"{construct} exporting {len(coords)} atoms", flush=True)
    structure = parmed.openmm.load_topology(top, system, xyz=coords*unit.angstrom)
    for i, atom in enumerate(structure.atoms):
        atom.mass = system.getParticleMass(i).value_in_unit(unit.dalton)
    structure.box = [*box, 90., 90., 90.]
    require(abs(sum(a.charge for a in structure.atoms)) < 1e-5, "non-neutral full box")
    first_top = out/first/"system.prmtop"
    structure.save(str(first_top))
    # The Amber creation timestamp is metadata. Fix its width and value for byte replay.
    with first_top.open("r+b") as stream:
        line = stream.readline()
        prefix, date = line.split(b"DATE = ")
        require(len(date.rstrip()) == 18, "unexpected Amber version header")
        stream.seek(0)
        stream.write(prefix+b"DATE = 01/01/00  00:00:00\n")
    shutil.copyfile(first_top, out/second/"system.prmtop")
    for label, (_, pos, _) in prepared.items():
        coords = np.vstack([pos, environment])
        structure.coordinates = coords
        structure.save(str(out/label/"system.inpcrd"), format="rst7")
    del structure, system, ff, top, model
    gc.collect()
    for label, (_, pos, _) in prepared.items():
        dest = out/label
        restart = app.AmberInpcrdFile(str(dest/"system.inpcrd"))
        coords = np.vstack([pos, environment])
        reread = restart.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        require(reread.shape == coords.shape and np.max(abs(reread-coords)) < 1e-6,
                "Amber coordinate readback differs")
        require(np.allclose(np.diag([v.value_in_unit(unit.angstrom) for v in restart.getBoxVectors(asNumpy=True)]), box),
                "Amber box readback differs")
        (dest/"import.toml").write_text(IMPORT)
        report = {"label": label, "mature_sha256": selected[label][1], "solute_atoms": nprotein,
                  "solute_charge_e": charge, "system_atoms": len(coords), "box_A": box.tolist(),
                  "frame_translation_A": shift.tolist(), "openmm": mm.version.version, "parmed": parmed.__version__,
                  "source_sha256": SOURCE_PINS,
                  **metrics, "files_sha256": {f.name: digest(f.read_bytes()) for f in sorted(dest.iterdir())}}
        (dest/"build.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("construct", choices=("reference", "R334X", "E343K", "E343D"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output directory already exists")
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        staged = Path(tmp)/"package"
        staged.mkdir()
        build(args.construct, staged)
        staged.rename(args.output)
