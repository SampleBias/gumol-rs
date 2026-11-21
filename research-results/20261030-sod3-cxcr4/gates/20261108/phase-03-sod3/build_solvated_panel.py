#!/usr/bin/env python3
"""Prepare reduced SOD3 sensitivity systems in explicit TIP3P water."""

import argparse
from collections import Counter
import io
import json
from pathlib import Path
import random
import tempfile
import xml.etree.ElementTree as ET

import numpy as np

from audit_sequence_panel import sha
from build_asn89_glycan import build
from build_common_core import residues, xyz
from build_intact_panel import derive, PANEL
from build_model_targets import ROLES
from build_site_coordinates import deposited_sites
from check_glycopeptide import ALIASES, LINKS, SUGARS

FILES = ("amber14/protein.ff14SB.xml", "amber14/GLYCAM_06j-1.xml", "amber14/tip3p.xml")
HISTIDINES = {96:"HIE", 98:"HID", 113:"HIE", 121:"HIE", 124:"HIE", 163:"HID"}
DISULFIDES = [(chain, i, chain, j) for chain in "ABCD" for i,j in ((45,190),(107,189))]
DISULFIDES += [("A",219,"D",219), ("B",219,"C",219)]
# Amber frcmod.ions1lm_126_tip3p Cu+ entry, Rmin/2 (angstrom) and epsilon (kcal/mol).
SIGMA_NM = 2*1.201*.1/2**(1/6)
COPPER = f"""<ForceField><AtomTypes><Type name="Cu1-tip3p" class="Cu1-tip3p" element="Cu" mass="63.55"/></AtomTypes>
<Residues><Residue name="CU1"><Atom name="CU" type="Cu1-tip3p" charge="1"/></Residue></Residues>
<NonbondedForce coulomb14scale="0.8333333333333334" lj14scale="0.5"><UseAttributeFromResidue name="charge"/>
<Atom type="Cu1-tip3p" sigma="{SIGMA_NM}" epsilon="{.001123*4.184}"/></NonbondedForce></ForceField>"""


def protein_template(residue, pos):
    if pos == 1:
        return "N"+residue
    if pos == 222:
        return "C"+residue
    if residue == "HIS":
        return HISTIDINES.get(pos, "HIE")
    if residue == "CYS" and pos in (45,107,189,190,219):
        return "CYX"
    if pos == 89:
        return "NLN"
    return residue


def prepare_solute(construct):
    from openmm import app, unit
    from openmm.app import element
    paired = (PANEL/"alternatives/paired-AD-BC.pdb").read_bytes()
    protein = derive(paired.decode("ascii"), construct)
    pdb, graft = build(construct, protein_bytes=protein.encode("ascii"))
    protein_atoms = residues(pdb)
    data = Path(app.__file__).resolve().parent/"data"
    templates = {r.get("name"):r for file in FILES for r in ET.parse(data/file).findall(".//Residues/Residue")}
    ff = app.ForceField(*FILES, io.StringIO(COPPER))
    topo = app.Topology()
    positions, hydrogens, template_names = [], [], []
    atoms = {}

    def add_residue(chain, number, name, template, rows):
        residue = topo.addResidue(name, chain, str(number))
        template_names.append(template)
        group = {}
        for atom, row in rows.items():
            group[atom] = topo.addAtom(atom, element.get_by_symbol(row[76:78].strip()), residue)
            positions.append(xyz(row)*.1)
            atoms[chain.id,number,atom] = group[atom]
        h = []
        if template != "CU1":
            want = {a.get("name") for a in templates[template].findall("Atom") if not a.get("name").startswith("H")}
            if set(group) != want:
                raise ValueError(f"{chain.id}/{number}/{template} heavy atoms differ: {set(group)^want}")
            for b in templates[template].findall("Bond"):
                a1,a2 = b.get("atomName1"),b.get("atomName2")
                if a1 in group and a2 in group:
                    topo.addBond(group[a1],group[a2])
                elif a1 in group:
                    h.append((a2,a1))
                elif a2 in group:
                    h.append((a1,a2))
        hydrogens.append(h)

    # Keep each covalently linked dimer and its two glycans contiguous in Amber order.
    for c in "ADBC":
        chain = topo.addChain(c)
        for i, rows in protein_atoms[c].items():
            name = rows["CA"][17:20].strip()
            add_residue(chain, i, name, protein_template(name,i), rows)
            if i>1:
                topo.addBond(atoms[c,i-1,"C"], atoms[c,i,"N"])
        g = dict(zip("ABCD","EFGH"))[c]
        chain = topo.addChain(g)
        sugars = {}
        for row in pdb.splitlines():
            if row.startswith("HETATM") and row[21]==g:
                atom = row[12:16].strip()
                sugars.setdefault(int(row[22:26]),{})[ALIASES.get(row[17:20],{}).get(atom,atom)] = row
        for i, template in enumerate(SUGARS,1):
            add_residue(chain,i,template,template,sugars[i])
        for i,a,j,b in LINKS:
            topo.addBond(atoms[(g,i,a) if i else (c,89,a)],atoms[g,j,b])
    for c,i,other,j in DISULFIDES:
        topo.addBond(atoms[c,i,"SG"],atoms[other,j,"SG"])
    for chain,(metals,_) in deposited_sites().items():
        for name,template,idx in (("Cu-A","CU1",225),("Zn","ZN",226)):
            row = metals[name]
            add_residue(topo.addChain(chain),idx,template,template,{row[12:16].strip():row})
    model = app.Modeller(topo,np.array(positions)*unit.nanometer)
    random.seed(8903)
    model.addHydrogens(variants=hydrogens,platform=cpu_platform())
    return ff, model, template_names, {"paired_reference_sha256":sha(paired),"grafted_pdb_sha256":sha(pdb.encode("ascii")),
            "template_xml_sha256":{f:sha((data/f).read_bytes()) for f in FILES},
            "copper_xml_sha256":sha(COPPER.encode()),"contacts":graft["chains"]}


def cpu_platform():
    from openmm import Platform
    return Platform.getPlatformByName("CPU")


def residue_templates(model, names):
    return {r:n for r,n in zip(model.topology.residues(),names)}


def build_package(construct, output):
    from openmm import Vec3, app, unit, version
    import parmed as pmd

    ff, model, names, provenance = prepare_solute(construct)
    solute_atoms = model.topology.getNumAtoms()
    solute_residues = model.topology.getNumResidues()
    solute_xyz = model.positions.value_in_unit(unit.nanometer)
    # Orthorhombic box with at least 1.1 nm clearance at each face before adding solvent.
    box_nm = np.ceil((np.ptp(solute_xyz,axis=0)+2.2)*10)/10
    random.seed(20261120)
    model.addSolvent(ff,model="tip3p",boxSize=Vec3(*box_nm)*unit.nanometer,
                     ionicStrength=.15*unit.molar,neutralize=True,residueTemplates=residue_templates(model,names))
    system = ff.createSystem(model.topology,nonbondedMethod=app.PME,nonbondedCutoff=1.*unit.nanometer,
                             constraints=None,rigidWater=False,removeCMMotion=False,
                             residueTemplates=residue_templates(model,names))
    structure = pmd.openmm.load_topology(model.topology,system,xyz=model.positions)
    structure.box = [*(10*box_nm),90.,90.,90.]
    # ParmEd derives types from the OpenMM nonbonded parameters. Keep the physical mass of each atom.
    for i, atom in enumerate(structure.atoms):
        atom.mass = system.getParticleMass(i).value_in_unit(unit.dalton)
    structure.save(str(output/"system.prmtop"))
    structure.save(str(output/"system.inpcrd"),format="rst7")
    counts = Counter(r.name for r in list(model.topology.residues())[solute_residues:])
    with (output/"solute-atoms.tsv").open("w") as f:
        print("amber_index\tchain\tmature_or_hetero\tresidue\tatom\ttemplate",file=f)
        for atom in model.topology.atoms():
            if atom.index==solute_atoms:
                break
            r = atom.residue
            print(atom.index+1,r.chain.id,r.id,r.name,atom.name,names[r.index],sep="\t",file=f)
    charge = sum(a.charge for a in structure.atoms)
    if abs(charge)>1.e-5:
        raise ValueError(f"non-neutral system: {charge}")
    result = {"construct":construct,"state":"reduced Cu(I)/Zn(II), nonbonded ion comparator",
              "source":provenance,"openmm":version.version,"parmed":pmd.__version__,
              "solute_atoms":solute_atoms,"solute_residues":solute_residues,"particles":len(structure.atoms),
              "box_nm":box_nm.tolist(),"net_charge_e":float(charge),"solvent_and_salt":dict(counts),
              "files_sha256":{p.name:sha(p.read_bytes()) for p in sorted(output.iterdir())}}
    (output/"build.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    (output/"import.toml").write_bytes(Path(__file__).with_name("solvated-import.toml").read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("construct",choices=ROLES)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("output path already exists")
    with tempfile.TemporaryDirectory(dir=args.output.parent) as scratch:
        stage = Path(scratch)/"package"
        stage.mkdir()
        build_package(args.construct,stage)
        stage.rename(args.output)
