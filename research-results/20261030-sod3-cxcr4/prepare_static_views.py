#!/usr/bin/env python3
"""Make visual-only structure views from the deposited PDB files.

These files are not parameterized models or molecular-dynamics trajectories.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parent
DEST = ROOT / "views"
DEST.mkdir(exist_ok=True)


def atom(line):
    return line.startswith("ATOM  ") and line[21] == "A" and line[16] in " A"


def normalize_alt(line):
    return line[:16] + " " + line[17:]


def centered(lines):
    """Translate the view to the origin without changing internal distances."""
    atoms = [line for line in lines if line.startswith(("ATOM  ", "HETATM"))]
    center = [sum(float(line[i:i + 8]) for line in atoms) / len(atoms) for i in (30, 38, 46)]
    output = []
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            xyz = [float(line[i:i + 8]) - center[j] for j, i in enumerate((30, 38, 46))]
            line = line[:30] + "".join(f"{value:8.3f}" for value in xyz) + line[54:]
        output.append(line)
    return output


sod3 = [
    "REMARK STATIC VIEW OF DEPOSITED 2JLP CHAIN A; NOT A SIMULATION TRAJECTORY",
    "REMARK RESIDUES 38-205 AND COPPER ALTERNATE A AND ZINC ONLY",
]
for line in (ROOT / "source/2jlp.pdb").read_text().splitlines():
    if atom(line) and 38 <= int(line[22:26]) <= 205:
        sod3.append(normalize_alt(line))
    if line.startswith("HETATM") and line[21] == "A" and line[76:78].strip() in {"CU", "ZN"} and line[16] in " A":
        sod3.append(normalize_alt(line))
sod3 += ["TER", "END"]
(DEST / "sod3-2jlp-static.pdb").write_text("\n".join(centered(sod3)) + "\n")

cxcr4 = [
    "REMARK STATIC VIEW OF DEPOSITED 3ODU CHAIN A; NOT A SIMULATION TRAJECTORY",
    "REMARK RESIDUES 2-26 MISSING; L125W RETAINED; LIGAND AND T4 INSERT OMITTED",
    "REMARK DISPLAY CHAIN B IS ORIGINAL CHAIN A RESIDUES 230-319; GAP AT 229/230",
]
inserted_gap = False
for line in (ROOT / "source/3odu.pdb").read_text().splitlines():
    if not atom(line):
        continue
    number = int(line[22:26])
    if not 2 <= number <= 319:
        continue
    line = normalize_alt(line)
    if number >= 230:
        if not inserted_gap:
            cxcr4.append("TER")
            inserted_gap = True
        line = line[:21] + "B" + line[22:]
    cxcr4.append(line)
cxcr4 += ["TER", "END"]
(DEST / "cxcr4-3odu-static.pdb").write_text("\n".join(centered(cxcr4)) + "\n")
