#!/usr/bin/env python3
"""Build the capped Asn89 glycopeptide with ff14SB and GLYCAM06j-1, and test its energy."""

import argparse
import csv
import io
import json
from pathlib import Path
import random
import xml.etree.ElementTree as ET

import numpy as np

from audit_sequence_panel import sha
from build_asn89_glycan import LINKS, PINS, ROLES, build
from build_common_core import residues, xyz
from build_intact_panel import PANEL

SUGARS = ("UYB","4YB","VMB","2MA","4YB","6LB","2MA","4YB","0fA","6LB","0SA","0SA")
ALIASES = {"NAG":{"C7":"C2N","O7":"O2N","C8":"CME"}, "SIA":{"C10":"C5N","O10":"O5N","C11":"CME"}}


def link_atoms(line):
    return tuple((line[k+9], int(line[k+10:k+14]), line[k:k+4].strip()) for k in (12,42))


def evaluate(data, chain, output=None):
    from openmm import Context, LocalEnergyMinimizer, NonbondedForce, Platform, VerletIntegrator, XmlSerializer, unit, version
    from openmm import app
    from openmm.app import Element

    text = data.decode("ascii")
    rows = text.splitlines()
    gly_chain = dict(zip("ABCD","EFGH"))[chain]
    protein = residues(text)[chain]
    cap1 = {"CH3":protein[88]["CA"], "C":protein[88]["C"], "O":protein[88]["O"]}
    cap2 = {"N":protein[90]["N"], "CH3":protein[90]["CA"]}
    fragments = [("ACE",cap1), ("NLN",protein[89]), ("NME",cap2)]
    sugars = {}
    for row in rows:
        if row.startswith("HETATM") and row[21] == gly_chain:
            atoms = sugars.setdefault(int(row[22:26]),{})
            name = row[12:16].strip()
            atoms[ALIASES.get(row[17:20],{}).get(name,name)] = row
    fragments.extend((name,sugars[j]) for j,name in enumerate(SUGARS,1))
    ff_root = Path(app.__file__).resolve().parent/"data"
    files = ("amber14/protein.ff14SB.xml", "amber14/GLYCAM_06j-1.xml")
    templates = {r.attrib["name"]:r for filename in files
                 for r in ET.parse(ff_root/filename).findall(".//Residues/Residue")}
    topology = app.Topology()
    peptide, glycan = topology.addChain(chain), topology.addChain(gly_chain)
    groups, points, hydrogens, by_serial = [], [], [], {}
    for j,(name,atoms) in enumerate(fragments):
        res = topology.addResidue(name, peptide if j<3 else glycan, str(j+88 if j<3 else j-2))
        group = {}
        for atom,row in atoms.items():
            group[atom] = topology.addAtom(atom,Element.getBySymbol(row[76:78].strip()),res)
            by_serial[int(row[6:11])] = group[atom]
            points.append(xyz(row)*.1)
        expected = {a.attrib["name"] for a in templates[name].findall("Atom") if not a.attrib["name"].startswith("H")}
        if set(group) != expected:
            raise ValueError(f"heavy atoms disagree with {name}: {set(group)^expected}")
        h = []
        for bond in templates[name].findall("Bond"):
            a,b = bond.attrib["atomName1"],bond.attrib["atomName2"]
            if a in group and b in group:
                topology.addBond(group[a],group[b])
            elif a in group:
                h.append((b,a))
            elif b in group:
                h.append((a,b))
        hydrogens.append(h)
        groups.append(group)
    topology.addBond(groups[0]["C"],groups[1]["N"])
    topology.addBond(groups[1]["C"],groups[2]["N"])
    seen = set()
    for row in rows:
        if not row.startswith("LINK"):
            continue
        (first,n,a),(second,m,b) = link_atoms(row)
        if second == gly_chain:
            if first == chain and n == 89:
                origin = 0
            elif first == gly_chain:
                origin = n
            else:
                raise ValueError("link across unrelated glycan chains")
            edge = (origin,a,m,b)
            if edge in seen or edge not in LINKS:
                raise ValueError(f"unexpected or duplicate glycan linkage {edge}")
            topology.addBond(groups[origin+2 if origin else 1][a],groups[m+2][b])
            seen.add(edge)
    if seen != set(LINKS):
        raise ValueError("incomplete PDB linkage graph")
    expected_edges = {frozenset((a.index,b.index)) for a,b in topology.bonds() if a.residue.chain == glycan or b.residue.chain == glycan}
    coordinate_edges = set()
    for row in rows:
        if not row.startswith("CONECT"):
            continue
        first,*neighbors = map(int,row[6:].split())
        if first not in by_serial:
            continue
        for j in neighbors:
            if j in by_serial:
                a,b = by_serial[first],by_serial[j]
                if a.residue.chain == glycan or b.residue.chain == glycan:
                    coordinate_edges.add(frozenset((a.index,b.index)))
    if coordinate_edges != expected_edges:
        raise ValueError("PDB sugar bonds disagree with the specified GLYCAM templates")
    ff = app.ForceField(*files)
    modeller = app.Modeller(topology, np.array(points)*unit.nanometer)
    cpu = Platform.getPlatformByName("CPU")
    saved_random_state = random.getstate()
    try:
        random.seed(89)
        modeller.addHydrogens(platform=cpu,variants=hydrogens)
    finally:
        random.setstate(saved_random_state)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None,
                             residueTemplates={r:r.name for r in modeller.topology.residues()})
    nb = next(f for f in system.getForces() if isinstance(f,NonbondedForce))
    total = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(nb.getNumParticles()))
    if abs(total+2) > 1.e-5:
        raise ValueError(f"unexpected glycopeptide charge {total}")
    physical = XmlSerializer.serialize(system)
    heavy = [a.index for a in modeller.topology.atoms() if a.element.symbol != "H"]
    for i in heavy:
        system.setParticleMass(i, 0)
    context = Context(system,VerletIntegrator(.001),cpu,{"Threads":"1"})
    context.setPositions(modeller.positions)
    LocalEnergyMinimizer.minimize(context, tolerance=2., maxIterations=2000)
    state = context.getState(getEnergy=True,getForces=True,getPositions=True)
    pos = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    grad = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    if (not np.isfinite(energy) or not np.isfinite(grad).all()
            or not np.allclose(pos[heavy],points,atol=1.e-9,rtol=0)):
        raise ValueError("nonfinite energy/forces or moved heavy atoms")
    if output:
        output.mkdir(parents=True, exist_ok=True)
        (output/"system.xml").write_text(physical)
        with (output/"positions.pdb").open("w") as stream:
            app.PDBFile.writeFile(modeller.topology,state.getPositions(),stream,keepIds=True)
    return {"pdb_sha256":sha(data),"protein_chain":chain,"glycan_chain":gly_chain,
            "openmm": version.full_version, "force_fields_sha256":{f:sha((ff_root/f).read_bytes()) for f in files},
            "templates": [r.name for r in modeller.topology.residues()], "charge_e":total,
            "particles":system.getNumParticles(),"heavy_atoms":len(heavy),"glycan_links":len(seen),"glycan_edges_matching_force_field":len(expected_edges),
            "bonds":modeller.topology.getNumBonds(),"H_relaxed_energy_kJ_mol":energy,
            "max_H_force_kJ_mol_nm":float(max(np.linalg.norm(grad[a.index]) for a in modeller.topology.atoms() if a.element.symbol=="H"))}


def check_metal_views(text,links,construct):
    from openmm import unit
    from openmm.app import PDBFile
    from build_site_coordinates import deposited_sites, place

    selections = []
    selection_file = PANEL / "atom-selections.tsv"
    with selection_file.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            atom = row["atom"]
            if atom == "SG/OG_by_construct":
                atom = "OG" if construct == "SOD3_C195S_mature" else "SG"
            selections.append(((row["chain"], int(row["mature"]), atom), row[construct]))
    views = {}
    for alt in "AB":
        for water in ("include","omit"):
            output = place(text,alt,water,glycosylated=True)
            model = PDBFile(io.StringIO(output))
            positions = model.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
            def key(a):
                return a.residue.chain.id,int(a.residue.id),a.name
            serials = {key(a):a.id for a in model.topology.atoms()}
            if any(serials.get(atom) != serial for atom, serial in selections):
                raise ValueError("protein selection changed in glycosylated metal view")
            sites = {key(a):positions[a.index] for a in model.topology.atoms() if a.residue.name in {"CU","ZN","HOH"}}
            expected = {}
            for chain,(metals,waters) in deposited_sites().items():
                for row in [metals["Cu-"+alt],metals["Zn"],*(waters if water=="include" else [])]:
                    expected[chain,int(row[22:26]),row[12:16].strip()] = xyz(row)
            bonds = {frozenset((key(a),key(b))) for a,b in model.topology.bonds()}
            if (sites.keys() != expected.keys() or not all(np.allclose(sites[k],p,rtol=0,atol=1.e-9) for k,p in expected.items())
                    or not all(frozenset(edge) in bonds for edge in links)):
                raise ValueError("site coordinates or sugar links changed in the combined model")
            views[f"Cu-{alt}/water-{water}"] = {"product_sha256":sha(output.encode("ascii")),
                                               "protein_selection_rows_checked":len(selections),
                                               "metal_and_water_positions":len(sites),"sugar_links":len(links)}
    return views


def panel_report():
    from openmm.app import PDBFile

    reports = {}
    for name in ROLES:
        text, entry = build(name)
        data = text.encode("ascii")
        entry["product_sha256"] = sha(data)
        pdb = PDBFile(io.StringIO(text))
        sizes = {c.id:sum(1 for _ in c.residues()) for c in pdb.topology.chains()}
        if sizes != {**dict.fromkeys("ABCD",222), **dict.fromkeys("EFGH",12)}:
            raise ValueError("reader disagrees with glycosylated chain inventory")
        def key(atom):
            return atom.residue.chain.id, int(atom.residue.id), atom.name
        edges = {frozenset((key(a),key(b))) for a,b in pdb.topology.bonds()}
        explicit = [link_atoms(row) for row in text.splitlines() if row.startswith("LINK")]
        if len(explicit) != 48 or not all(frozenset(edge) in edges for edge in explicit):
            raise ValueError("reader lost a glycan linkage")
        internal = {c:sum(all(k[0]==c for k in edge) and len({k[1] for k in edge})==1 for edge in edges)
                    for c in "EFGH"}
        if set(internal.values()) != {161}:
            raise ValueError("reader lost internal sugar bonds")
        entry["OpenMM_readback"] = {"residues":sizes, "LINK_edges":len(explicit), "sugar_intraresidue_bonds":internal}
        entry["combined_metal_views"] = check_metal_views(text,explicit,name)
        reports[name] = entry
        if name == "SOD3_reference":
            peptides = {chain:evaluate(data,chain) for chain in "ABCD"}
    return {"source_fragments":PINS, "constructs":reports,"reference_glycopeptides":peptides}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command",required=True)
    commands.add_parser("panel")
    peptide = commands.add_parser("peptide")
    peptide.add_argument("glycosylated_pdb",type=Path)
    peptide.add_argument("chain",choices="ABCD")
    peptide.add_argument("--output-dir",type=Path)
    args = parser.parse_args()
    result = panel_report() if args.command == "panel" else evaluate(args.glycosylated_pdb.read_bytes(),args.chain,args.output_dir)
    print(json.dumps(result,indent=2,allow_nan=False))
