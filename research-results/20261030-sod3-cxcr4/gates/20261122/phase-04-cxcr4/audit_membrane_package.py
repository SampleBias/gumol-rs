"""Recover Phase 4 selections, bonds, charges and packing from serialized Amber inputs."""

import argparse
import csv
import hashlib
import io
import json
import tarfile
from collections import Counter
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit
from openmm.app.internal.amber_file_parser import PrmtopLoader
from scipy.spatial import cKDTree

from audit_models import EXPECTED_SS, THREE, positions, rows
from build_mature_complexes import targets
from build_membrane_package import DATA, XML, append_copies, hydrogenate
from build_scaffold import HERE, pinned, require


def check_particles(raw, model, starts, residues):
    top = model.topology
    solute_size = top.getNumAtoms()
    for name, file in (("POP","POPC.pdb"), ("HOH","tip3p.pdb")):
        source = app.PDBFile(str(DATA/file))
        residue = next(r for r in source.topology.residues() if r.name == name)
        append_copies(top, residue, 1, "X")
    for name, element in (("NA",app.element.sodium), ("CL",app.element.chlorine)):
        top.addAtom(name, element, top.addResidue(name,top.addChain()))
    system = app.ForceField(*XML).createSystem(top, constraints=None, rigidWater=False, removeCMMotion=False)
    nb, = (f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    ids = list(range(solute_size))
    groups = {r.name: [a.index for a in r.atoms()] for r in top.residues() if next(r.atoms()).index >= solute_size}
    n_solute_residues = int(np.searchsorted(starts,solute_size))
    for name in residues[n_solute_residues:]:
        ids.extend(groups[name])
    require(len(ids) == raw.getNumAtoms(), "Amber particle count differs from component templates")
    params = []
    for j in range(system.getNumParticles()):
        q,s,e = nb.getParticleParameters(j)
        params.append((q.value_in_unit(unit.elementary_charge),s.value_in_unit(unit.nanometer),
                       e.value_in_unit(unit.kilojoule_per_mole), system.getParticleMass(j).value_in_unit(unit.dalton)))
    ref = np.array(params)[ids]
    lj = np.array(raw.getNonbondTerms())
    actual = np.column_stack([raw.getCharges(), lj[:,0]*2/2**(1/6), lj[:,1], raw.getMasses()])
    err = abs(actual-ref)
    err[(actual[:,2] == 0) & (ref[:,2] == 0),1] = 0
    errors = np.max(err,axis=0)
    require(max(errors) < 1e-6, f"Amber particle charge, LJ or mass differs: {errors}")
    return errors.tolist()


def check_solute_parameters(model, raw, edges):
    src = app.ForceField(XML[0]).createSystem(model.topology, constraints=None, removeCMMotion=False)
    size = src.getNumParticles()
    require([a.name for a in model.topology.atoms()] == raw.getAtomNames()[:size], "source atom order differs")
    require({tuple(sorted((a.index,b.index))) for a,b in model.topology.bonds()} == edges, "source bond graph differs")
    tors, = (f for f in src.getForces() if isinstance(f, mm.PeriodicTorsionForce))
    nb, = (f for f in src.getForces() if isinstance(f, mm.NonbondedForce))
    def canonical(ids):
        return min(ids, ids[::-1])
    adjacent = [set() for _ in range(size)]
    for i,j in edges:
        adjacent[i].add(j)
        adjacent[j].add(i)
    paths = {canonical((a,b,c,d)) for b,c in edges for a in adjacent[b]-{c} for d in adjacent[c]-{b} if a!=d}
    explicit = set()
    for key in ("DIHEDRALS_INC_HYDROGEN", "DIHEDRALS_WITHOUT_HYDROGEN"):
        terms = np.asarray(raw._raw_data[key], dtype=int).reshape(-1,5)
        for a,b,c,d,_ in terms[(terms[:,0] < 3*size) & (terms[:,3] >= 0)]:
            explicit.add(canonical((a//3,b//3,abs(c)//3,d//3)))
    absent = paths-explicit
    for j in range(tors.getNumTorsions()):
        a,b,c,d,_,_,k = tors.getTorsionParameters(j)
        if canonical((a,b,c,d)) in absent:
            require(abs(k.value_in_unit(unit.kilojoule_per_mole)) <= 1e-12, "active source torsion lost on Amber export")
    exceptions = {tuple(sorted((i,j))): (qq/scee, rmin/2**(1/6), eps/scnb)
                  for i,j,qq,rmin,eps,scee,scnb in raw.get14Interactions() if i<size and j<size}
    excluded = {(i,j) for i, neighbors in enumerate(raw.getExcludedAtoms()[:size]) for j in neighbors}
    largest = np.zeros(3)
    for j in range(nb.getNumExceptions()):
        i,k,qq,sigma,epsilon = nb.getExceptionParameters(j)
        pair = tuple(sorted((i,k)))
        require(pair in excluded, "source exclusion lost")
        excluded.remove(pair)
        got = np.array(exceptions.pop(pair,(0.,0.,0.)))
        target = np.array([qq.value_in_unit(unit.elementary_charge**2), sigma.value_in_unit(unit.nanometer),
                           epsilon.value_in_unit(unit.kilojoule_per_mole)])
        error = abs(got-target)
        if max(abs(got[2]), abs(target[2])) < 1e-12:
            error[1] = 0.
        largest = np.maximum(largest, error)
    require(not exceptions and not excluded and max(largest) < 1e-6, "Amber solute 1-4 coefficients or exclusions differ")
    return {"proper_solute_paths_without_Amber_term": len(absent), "active_source_torsions_on_those_paths": 0,
            "solute_exclusions": nb.getNumExceptions(), "max_14_error_e2_nm_kJ_mol": largest.tolist()}


def audit(directory):
    evidence = json.loads((directory/"build.json").read_text())
    for name in ("system.prmtop", "system.inpcrd", "import.toml", "solute-atoms.tsv", "tm-amber-indices.txt"):
        with (directory/name).open("rb") as stream:
            require(hashlib.file_digest(stream,"sha256").hexdigest() == evidence["files_sha256"][name],
                    f"package checksum differs: {name}")
    label = evidence["label"]
    sequences = targets(label.removeprefix("CXCR4_").split("-")[0])
    with tarfile.open(HERE/"mature/complexes.tar.xz") as archive:
        source = pinned(archive.extractfile(label+".pdb").read(), evidence["mature_sha256"])
    pdb = app.PDBFile(io.StringIO(source))
    original = positions(pdb)
    raw = PrmtopLoader(str(directory/"system.prmtop"))
    charges = np.array(raw.getCharges())
    numbers = np.array(raw._raw_data["ATOMIC_NUMBER"], dtype=int)
    names = raw.getAtomNames()
    residues = raw._raw_data["RESIDUE_LABEL"]
    starts = np.array([*raw._raw_data["RESIDUE_POINTER"], raw.getNumAtoms()+1], dtype=int)-1
    restart = app.AmberInpcrdFile(str(directory/"system.inpcrd"))
    coords = restart.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    box = np.array([v.value_in_unit(unit.angstrom) for v in restart.getBoxVectors(asNumpy=True)])
    require(np.allclose(box, np.diag(evidence["box_A"])) and np.isfinite(coords).all(), "Amber box or coordinates")
    edges = set()
    for key in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        terms = np.asarray(raw._raw_data[key], dtype=int).reshape(-1, 3)
        edges.update(tuple(sorted((a//3,b//3))) for a,b in terms[:, :2] if a//3 < evidence["solute_atoms"])
    mapping = {}
    shift = np.array(evidence["frame_translation_A"])
    source_error = 0.
    expected_joins = set()
    residue_index = 0
    for ch in "ABCDG":
        seq, start, end = sequences[ch]
        for i in range(start, end+1):
            rname = residues[residue_index]
            require(THREE[rname] == seq[i-1], f"Amber sequence at {ch}{i}")
            indices = range(starts[residue_index], starts[residue_index+1])
            atom_ids = {names[j]: j for j in indices}
            require(len(atom_ids) == len(indices), "duplicate Amber atom")
            if rname == "HIS":
                require("HE2" in atom_ids and "HD1" not in atom_ids, "Amber histidine protonation")
            for a, j in atom_ids.items():
                mapping[ch,i,a] = j
                if numbers[j] > 1:
                    error = np.linalg.norm(coords[j]-shift-original[ch,i,a])
                    source_error = max(source_error, error)
            if i > start:
                expected_joins.add(tuple(sorted((mapping[ch,i-1,"C"], atom_ids["N"]))))
            residue_index += 1
    require(starts[residue_index] == evidence["solute_atoms"] and len(original) == sum(numbers[:starts[residue_index]]>1)
            and source_error < 2e-6, "Amber solute coordinate mapping")
    expected_links = {tuple(sorted((mapping[ch,i,"SG"],mapping[ch,j,"SG"]))) for ch,i,j in EXPECTED_SS}
    atom_residues = np.repeat(np.arange(len(residues)), np.diff(starts))
    require({(a,b) for a,b in edges if atom_residues[a] != atom_residues[b]} == expected_joins | expected_links,
            "Amber interresidue bonds differ")
    with (directory/"solute-atoms.tsv").open() as f:
        recorded = [(r["chain"], int(r["author_residue"]), r["atom"], int(r["amber_index"])-1)
                    for r in csv.DictReader(f, delimiter="\t")]
    require(len(recorded) == len(mapping) and set(recorded) == {(*k, j) for k,j in mapping.items()}, "Amber solute map")
    tm = [mapping["A",int(r["chain_A_auth_pos"]),r["atom"]]+1 for r in rows(HERE/"scaffold/tm-backbone.tsv")]
    require(tm == list(map(int,(directory/"tm-amber-indices.txt").read_text().split())) and len(set(tm)) == 592,
            "Amber transmembrane mapping")
    counts = Counter(residues[residue_index:])
    require(counts == {"POP": 2*evidence["lipids_per_leaflet"], "HOH": evidence["water_molecules"],
                       "NA": evidence["sodium"], "CL": evidence["chloride"]}, "Amber solvent composition")
    group_q = np.add.reduceat(charges, starts[:-1])
    env_names = np.array(residues[residue_index:])
    for name, expected in (("POP", 0), ("HOH", 0), ("NA", 1), ("CL", -1)):
        require(np.max(abs(group_q[residue_index:][env_names == name]-expected)) < 1e-5, "Amber environment charges")
    charge = sum(group_q[:residue_index])
    require(abs(charge-evidence["solute_charge_e"]) < 1e-4 and abs(charges.sum()) < 1e-4, "Amber charge readback")
    length = np.diag(box)
    env = np.flatnonzero((np.arange(len(numbers)) >= starts[residue_index]) & (numbers > 1))
    pairs = cKDTree(coords[env] % length, boxsize=length).query_pairs(2.2, output_type="ndarray")
    bonded_groups = atom_residues[env[pairs]]
    require(not np.any(bonded_groups[:,0] != bonded_groups[:,1]), "intermolecular environment heavy-atom clash")
    protein = np.flatnonzero(numbers[:starts[residue_index]] > 1)
    clearance = cKDTree(coords[protein] % length, boxsize=length).query(coords[env] % length)[0].min()
    require(clearance >= 2.99, "Amber protein-environment clearance")
    pz = coords[[j for j in env if names[j] == "P"], 2]-shift[2]
    require(np.sum(pz>0) == np.sum(pz<0) == evidence["lipids_per_leaflet"], "Amber leaflet occupancy")
    model = hydrogenate(pdb)
    source_check = check_solute_parameters(model, raw, edges)
    particle_errors = check_particles(raw,model,starts,residues)
    return {**source_check, "max_particle_errors_e_nm_kJ_mol_Da": particle_errors, "label": label, "system_atoms": raw.getNumAtoms(), "solute_atoms": len(mapping),
            "protein_charge_e": round(float(charge), 5), "net_charge_e": round(float(charges.sum()), 6),
            "tm_indices": len(tm), "peptide_bonds": len(expected_joins), "disulfides": len(expected_links),
            "protein_environment_min_A": round(float(clearance), 4),
            "max_mapped_heavy_atom_error_A": float(source_error), "environment": dict(counts)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    print(json.dumps(audit(parser.parse_args().package), indent=2, allow_nan=False))
