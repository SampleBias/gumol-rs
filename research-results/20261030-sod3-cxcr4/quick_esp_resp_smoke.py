#!/usr/bin/env python3
"""Run a small water QUICK-to-RESP tooling smoke test; not metal validation.

The water geometry and illustrative B3LYP/cc-pVDZ ESP job follow the QUICK
hands-on tutorial. This does not recommend that method for the SOD3 site or
establish compatibility with MCPB's bonded-parameter/Hessian workflow.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess


WATER_INPUT = """DFT B3LYP BASIS=cc-pVDZ CUTOFF=1.0e-9 DENSERMS=1.0e-6 ESP_CHARGE ESPGRID_SPACING=0.5

O -0.741530 1.752130 2.896280
H -1.111151 0.979769 3.352290
H -0.920500 2.036450 1.984040
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amberhome", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="new directory; must not exist")
    args = parser.parse_args()
    amber = args.amberhome.resolve()
    quick = amber / "bin/quick"
    antechamber = amber / "bin/antechamber"
    basis = amber / "AmberTools/src/quick/basis"
    for path in (quick, antechamber, basis / "basis_link"):
        if not path.is_file():
            raise FileNotFoundError(path)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    out = args.output_dir.resolve()
    (out / "water.in").write_text(WATER_INPUT)
    env = os.environ.copy()
    env.update({"AMBERHOME": str(amber), "QUICK_BASIS": str(basis), "OMP_NUM_THREADS": "1"})
    commands = [[str(quick), "water.in"],
                [str(antechamber), "-i", "water.out", "-fi", "quick", "-o", "water-resp.mol2",
                 "-fo", "mol2", "-c", "resp", "-nc", "0", "-s", "2"]]
    for index, command in enumerate(commands):
        result = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True, timeout=120)
        (out / f"command-{index+1}.stdout").write_text(result.stdout)
        (out / f"command-{index+1}.stderr").write_text(result.stderr)
        if result.returncode != 0:
            raise RuntimeError(f"command {index+1} failed with exit {result.returncode}; inspect {out}")
    log = (out / "water.out").read_text()
    energies = re.findall(r"TOTAL ENERGY\s*=\s*([-+0-9.]+)", log)
    if not energies or "REACH CONVERGENCE" not in log or "Normal Termination" not in log:
        raise ValueError("QUICK output did not report a converged normal termination")
    grid = out / "water.vdw"
    if not grid.is_file() or grid.stat().st_size == 0:
        raise ValueError("missing ESP grid")
    for stage in (1, 2):
        resp_log = (out / f"ANTECHAMBER_RESP{stage}.OUT").read_text()
        if not re.search(r"Convergence in\s+\d+ iterations", resp_log):
            raise ValueError(f"RESP stage {stage} did not report convergence")
    mol2 = (out / "water-resp.mol2").read_text()
    section = mol2.split("@<TRIPOS>ATOM\n", 1)[1].split("@<TRIPOS>", 1)[0]
    rows = [line.split() for line in section.splitlines() if line.strip()]
    if len(rows) != 3 or [r[1] for r in rows] != ["O1", "H1", "H2"]:
        raise ValueError("unexpected RESP atom sequence")
    charges = [float(r[8]) for r in rows]
    if (not all(math.isfinite(x) for x in charges) or abs(sum(charges)) > 1e-5
            or abs(charges[1] - charges[2]) > 1e-5):
        raise ValueError("water RESP charges violate net charge or hydrogen equivalence")
    record = {"scope": "Water-only serial QUICK ESP and AmberTools RESP smoke; not SOD3 or MCPB validation",
              "quick_documentation": "https://github.com/merzlab/QUICK-docs/blob/master/docs/source/hands-on-tutorials.rst",
              "method": "B3LYP/cc-pVDZ", "esp_grid_spacing_A": 0.5,
              "quick_sha256": hashlib.sha256(quick.read_bytes()).hexdigest(),
              "antechamber_program_sha256": hashlib.sha256((amber / "bin/wrapped_progs/antechamber").read_bytes()).hexdigest(),
              "total_energy_hartree": float(energies[-1]), "esp_grid_bytes": grid.stat().st_size,
              "resp_charges_e": dict(zip((r[1] for r in rows), charges)),
              "resp_total_charge_e": sum(charges), "commands": commands}
    (out / "summary.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
