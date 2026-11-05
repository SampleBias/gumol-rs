#!/usr/bin/env python3
"""Build and audit an MCPB step-1 reduced SOD3 probe, never a force field.

The input is a truncated monomer and the ion MOL2 files use placeholder atom
types. Hydrogens are placed without metals, several protonation states are
hypotheses, and water is omitted. No quantum calculation or fitting is run.
Generated QM files are renamed .UNREVIEWED and must not be run as-is.
"""

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess

import openmm
from openmm import Platform, Vec3
from openmm.app import Element, ForceField, Modeller, PDBFile, Topology
from openmm.unit import angstrom
from pdbfixer import PDBFixer

from audit_sod3_metal_conformers import atom


SCAFFOLD_ATOMS_SHA256 = "a81729fe085e175ee99229bbfaa3d06143f2c1a06ad297663e7a3a032dd429ac"
TAUTOMERS = {96: "HIE", 98: "HID", 113: "HIE", 121: "HIE", 124: "HIE", 163: "HID"}
DONORS = {"CU": {(96, "ND1"), (98, "NE2"), (163, "NE2")},
          "ZN": {(113, "ND1"), (121, "ND1"), (124, "ND1"), (127, "OD1")}}
BIND_ELEMENTS = {"N", "O", "S", "F", "CL", "BR", "I"}
CUTOFF_A = 2.4  # This probe only; not a chemically validated threshold.


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scaffold_atoms_sha(path):
    """Hash ordered atom identities and PDB-precision coordinates, not headers."""
    records = []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            a = atom(line)
            fields = [a["record"], a["chain"], str(a["resid"]), a["icode"], a["alt"],
                      a["residue"], a["name"], a["element"].upper()]
            fields.extend(f"{value:.3f}" for value in a["xyz"])
            records.append("|".join(fields))
    return hashlib.sha256(("\n".join(records) + "\n").encode()).hexdigest()


def gaussian_inventory(path):
    lines = path.read_text().splitlines()
    marks = [i for i, line in enumerate(lines) if re.fullmatch(r"\s*[+-]?\d+\s+\d+\s*", line)]
    if len(marks) != 1:
        raise ValueError(f"cannot uniquely locate charge/multiplicity in {path}")
    charge, multiplicity = map(int, lines[marks[0]].split())
    elements = []
    for line in lines[marks[0]+1:]:
        fields = line.split()
        if not fields:
            break
        if len(fields) != 4:
            raise ValueError(f"unexpected QM coordinate line in {path}")
        elements.append(fields[0])
    electrons = sum(Element.getBySymbol(symbol.capitalize()).atomic_number for symbol in elements) - charge
    if charge != 2 or multiplicity != 1 or electrons % 2:
        raise ValueError(f"unexpected charge, multiplicity or electron parity in {path}")
    return {"atoms": len(elements), "charge_hypothesis": charge,
            "multiplicity_hypothesis": multiplicity, "electrons": electrons}


def build(scaffold, amberhome, output_dir, threads=1):
    if scaffold_atoms_sha(scaffold) != SCAFFOLD_ATOMS_SHA256:
        raise ValueError("unrecognized SOD3 reference scaffold atom checksum")
    if threads < 1:
        raise ValueError("CPU threads must be positive")
    mcpb = amberhome.resolve() / "bin/MCPB.py"
    if not mcpb.is_file():
        raise FileNotFoundError(mcpb)
    if output_dir.exists():
        raise FileExistsError(output_dir)
    original = PDBFile(str(scaffold))
    original_atoms = list(original.topology.atoms())
    original_positions = original.positions.value_in_unit(angstrom)
    heavy = {(a.residue.id, a.name): tuple(original_positions[a.index]) for a in original_atoms
             if a.residue.name not in ("CU", "ZN") and a.element.symbol != "H"}
    if len(heavy) != len([a for a in original_atoms if a.residue.name not in ("CU", "ZN")
                           and a.element.symbol != "H"]):
        raise ValueError("duplicate protein atom identifiers")
    ions = {a.residue.name: tuple(original_positions[a.index]) for a in original_atoms
            if a.residue.name in ("CU", "ZN") and a.name == a.residue.name}
    if set(ions) != {"CU", "ZN"}:
        raise ValueError("expected one Cu and one Zn")
    disulfides = {tuple(sorted((int(a.residue.id), int(b.residue.id))))
                  for a, b in original.topology.bonds() if a.name == "SG" and b.name == "SG"}
    if disulfides != {(45, 190), (107, 189)}:
        raise ValueError(f"unexpected reference disulfide bonds: {disulfides}")
    fixer = PDBFixer(filename=str(scaffold))
    fixer.removeHeterogens(keepWater=False)
    residues = list(fixer.topology.residues())
    if [r.id for r in residues] != [str(i) for i in range(38, 206)]:
        raise ValueError("unexpected protein construct")
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    terminals = {r.id: list(names) for r, names in fixer.missingTerminals.items()}
    if fixer.missingResidues or fixer.missingAtoms or terminals != {"205": ["OXT"]}:
        raise ValueError("unexpected missing protein atoms or termini")
    fixer.addMissingAtoms(seed=20261105)
    residues = list(fixer.topology.residues())
    choices = [TAUTOMERS.get(int(r.id)) if r.name == "HIS" else None for r in residues]
    cpu = Platform.getPlatformByName("CPU")
    cpu.setPropertyDefaultValue("Threads", str(threads))
    model = Modeller(fixer.topology, fixer.positions)
    random.seed(20261105)
    selected = model.addHydrogens(ForceField("amber14-all.xml"), variants=choices, platform=cpu)
    post_bonds = list(model.topology.bonds())
    post_disulfides = {tuple(sorted((int(a.residue.id), int(b.residue.id))))
                       for a, b in post_bonds if a.name == "SG" and b.name == "SG"}
    if post_disulfides != disulfides:
        raise ValueError("hydrogenation changed the reference disulfide bonds")
    disulfide_residues = {str(i) for pair in disulfides for i in pair}
    if any((a.name == "SG" and a.residue.id in disulfide_residues and b.element.symbol == "H")
           or (b.name == "SG" and b.residue.id in disulfide_residues and a.element.symbol == "H")
           for a, b in post_bonds):
        raise ValueError("a disulfide sulfur was protonated")
    variants = {int(r.id): v for r, v in zip(residues, selected) if r.name == "HIS"}
    if any(variants.get(resid) != variant for resid, variant in TAUTOMERS.items()):
        raise ValueError("metal-ligand histidine variant mismatch")
    metals = Topology()
    chain = metals.addChain("E")
    positions = []
    for name, resid, element in (("CU", "225", "Cu"), ("ZN", "226", "Zn")):
        residue = metals.addResidue(name, chain, id=resid)
        metals.addAtom(name, Element.getBySymbol(element), residue)
        positions.append(Vec3(*ions[name]))
    model.add(metals, positions * angstrom)
    output_dir.mkdir(parents=True, exist_ok=False)
    output = output_dir.resolve()
    protein_path = output / "protein-hydrogenated-probe.pdb"
    with protein_path.open("x") as handle:
        handle.write("REMARK TRUNCATED REDUCED-STATE MCPB PROBE; NOT A SIMULATION INPUT\n")
        PDBFile.writeFile(model.topology, model.positions, handle, keepIds=True)
    # PDBFile emits generic HIS names. Restore the explicitly selected names
    # for MCPB's Amber library lookup without changing any coordinates.
    pdb_lines = []
    for line in protein_path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[17:20] == "HIS":
            line = line[:17] + variants[int(line[22:26])] + line[20:]
        pdb_lines.append(line)
    protein_path.write_text("\n".join(pdb_lines) + "\n")
    entries = []
    for line in pdb_lines:
        if line.startswith(("ATOM  ", "HETATM")):
            entry = atom(line)
            entry["serial"] = int(line[6:11])
            entries.append(entry)
    observed = {(str(a["resid"]), a["name"]): a for a in entries
                if a["chain"] == "A" and a["element"].upper() not in ("H", "D")}
    if not set(heavy).issubset(observed):
        raise ValueError("protein atom missing after hydrogenation")
    deviation = max(math.dist(xyz, observed[key]["xyz"]) for key, xyz in heavy.items())
    if deviation > 0.002:
        raise ValueError("protein heavy coordinates changed during hydrogenation")
    metal_atoms = {a["residue"]: a for a in entries if a["residue"] in ("CU", "ZN")}
    if set(metal_atoms) != {"CU", "ZN"} or any(math.dist(ions[n], metal_atoms[n]["xyz"]) > 0.002 for n in ions):
        raise ValueError("metal coordinates changed")
    closest_hydrogens = {}
    for name, ion in metal_atoms.items():
        hydrogen = min((a for a in entries if a["element"].upper() == "H"),
                       key=lambda a: math.dist(a["xyz"], ion["xyz"]))
        closest_hydrogens[name] = {"residue": hydrogen["resid"], "atom": hydrogen["name"],
                                   "distance_A": math.dist(hydrogen["xyz"], ion["xyz"])}
    intended_links = set()
    for name, requested in DONORS.items():
        ion = metal_atoms[name]
        selected_atoms = [a for a in entries if a["element"].upper() in BIND_ELEMENTS
                          and math.dist(a["xyz"], ion["xyz"]) <= CUTOFF_A]
        found = {(a["resid"], a["name"]) for a in selected_atoms}
        if found != requested or len(selected_atoms) != len(requested):
            raise ValueError(f"2.4 A diagnostic donor selection changed for {name}: {found}")
        intended_links.update((ion["serial"], a["serial"]) for a in selected_atoms)
    for name, atom_type, charge in (("CU", "Cu1", 1), ("ZN", "Zn2", 2)):
        # Placeholder types and formal ion charges allow model generation only.
        (output / f"{name}.mol2").write_text(
            f"@<TRIPOS>MOLECULE\n{name}\n1 0 1 0 0\nSMALL\nUSER_CHARGES\n\n"
            f"@<TRIPOS>ATOM\n1 {name} 0.0 0.0 0.0 {atom_type} 1 {name} {charge:.4f}\n"
            f"@<TRIPOS>BOND\n@<TRIPOS>SUBSTRUCTURE\n1 {name} 1\n"
        )
    config = ("original_pdb protein-hydrogenated-probe.pdb\n"
              f"ion_ids {metal_atoms['CU']['serial']} {metal_atoms['ZN']['serial']}\n"
              "ion_mol2files CU.mol2 ZN.mol2\nforce_field ff14SB\ngroup_name REDUCED_PROBE\n"
              f"cut_off {CUTOFF_A}\nsmmodel_spin 1\nlgmodel_spin 1\n")
    (output / "mcpb-probe.in").write_text(config)
    (output / "NOT_FOR_PRODUCTION.txt").write_text(
        "Diagnostic only: truncated monomer, guessed protonation, placeholder metal types, no QM or fitting.\n"
        "Generated QM files are unreviewed; do not run or use these files for MD.\n"
    )
    env = os.environ.copy()
    env["AMBERHOME"] = str(amberhome.resolve())
    result = subprocess.run([str(mcpb), "-i", "mcpb-probe.in", "-s", "1"],
                            cwd=output, env=env, text=True, capture_output=True, timeout=120)
    (output / "mcpb.stdout").write_text(result.stdout)
    (output / "mcpb.stderr").write_text(result.stderr)
    if result.returncode:
        raise RuntimeError(f"MCPB step 1 failed ({result.returncode}); inspect {output}")
    fingerprint = (output / "REDUCED_PROBE_standard.fingerprint").read_text()
    links = {(int(a), int(b)) for a, b in re.findall(r"(?m)^LINK\s+(\d+)-\S+\s+(\d+)-\S+", fingerprint)}
    if links != intended_links:
        raise ValueError(f"MCPB fingerprint metal links differ from the proposed graph: {links}")
    small = gaussian_inventory(output / "REDUCED_PROBE_small_opt.com")
    large = gaussian_inventory(output / "REDUCED_PROBE_large_mk.com")
    if (small["atoms"], large["atoms"]) != (102, 199):
        raise ValueError("unexpected MCPB small/large model atom counts")
    unreviewed = []
    for path in sorted(output.iterdir()):
        if path.suffix in (".com", ".inp"):
            destination = path.with_name(path.name + ".UNREVIEWED")
            path.rename(destination)
            unreviewed.append(destination.name)
    artifact_hashes = {path.name: sha(path) for path in sorted(output.iterdir()) if path.is_file()}
    record = {"scope": "Reduced-state truncated monomer MCPB step-1 probe; not a force field or QM result",
              "source_scaffold_sha256": sha(scaffold), "source_scaffold_atoms_sha256": SCAFFOLD_ATOMS_SHA256,
              "mcpb_py_sha256": sha(mcpb),
              "openmm_version": openmm.version.version, "pdbfixer_version": importlib.metadata.version("pdbfixer"),
              "hydrogen_placement_platform": "CPU",
              "hydrogen_placement_threads": threads, "random_seed": 20261105,
              "protein_residue_range_mature": [38, 205], "added_terminal_atoms": terminals,
              "reference_disulfides": [list(pair) for pair in sorted(disulfides)],
              "histidine_variants": variants, "max_source_heavy_coordinate_deviation_A": deviation,
              "nearest_metal_hydrogens": closest_hydrogens,
              "copper_alternate": "A, tentative reduced hypothesis", "water": "absent",
              "diagnostic_cutoff_A": CUTOFF_A, "metal_links": sorted([list(pair) for pair in links]),
              "small_model": small, "large_model": large, "qm_files_renamed_unreviewed": unreviewed,
              "artifact_sha256": artifact_hashes,
              "limitations": ["placeholder ion types, no validated parameters", "monomer is truncated and unglycosylated",
                              "hydrogen placement excluded metals and surrounding tetramer",
                              "protonation, oxidation, charge and spin remain hypotheses",
                              "no geometry optimization, Hessian, ESP, charge fit or QM validation"]}
    (output / "summary.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scaffold", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--amberhome", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(build(args.scaffold, args.amberhome, args.output_dir, args.threads), indent=2))


if __name__ == "__main__":
    main()
