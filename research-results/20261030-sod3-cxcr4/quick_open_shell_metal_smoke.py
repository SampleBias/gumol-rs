#!/usr/bin/env python3
"""Small open-shell Cu/Zn QUICK tooling check, not an SOD3 calculation.

An illustrative, unoptimized Cu(II)/Zn(II)/water geometry is used with a
minimal split-valence basis, purely to check open-shell SCF on this machine.
Neither its geometry nor method is suitable for production parameterization.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


INPUT = """UDFT B3LYP BASIS=3-21G CHARGE=4 MULT=2 SCF=150 DENSERMS=1.0e-6 ENERGY

Cu 0.0 0.0 0.0
Zn 6.5 0.0 0.0
O -2.0 0.0 0.0
H -2.40 0.89 0.0
H -2.40 -0.89 0.0
"""


def check_output(log):
    """Fail closed: QUICK can report normal termination after failed SCF."""
    if "RAN OUT OF CYCLES" in log or "REACH CONVERGENCE" not in log or "Normal Termination" not in log:
        raise ValueError("QUICK SCF did not converge with normal termination")
    alpha = re.search(r"NUMBER OF ALPHA ELECTRONS\s*=\s*(\d+)", log)
    beta = re.search(r"NUMBER OF BETA ELECTRONS\s*=\s*(\d+)", log)
    energies = re.findall(r"TOTAL ENERGY\s*=\s*([-+0-9.]+)", log)
    if not alpha or not beta or not energies or (int(alpha[1]), int(beta[1])) != (33, 32):
        raise ValueError("unexpected electron counts or missing energy")
    return float(energies[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amberhome", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path, help="new directory; must not exist")
    args = parser.parse_args()
    amber = args.amberhome.resolve()
    quick = amber / "bin/quick"
    basis = amber / "AmberTools/src/quick/basis"
    for path in (quick, basis / "basis_link", basis / "3-21G.BAS"):
        if not path.is_file():
            raise FileNotFoundError(path)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    out = args.output_dir.resolve()
    (out / "ions.in").write_text(INPUT)
    env = os.environ.copy()
    env.update({"AMBERHOME": str(amber), "QUICK_BASIS": str(basis), "OMP_NUM_THREADS": "1"})
    result = subprocess.run([str(quick), "ions.in"], cwd=out, env=env,
                            capture_output=True, text=True, timeout=120)
    (out / "stdout.txt").write_text(result.stdout)
    (out / "stderr.txt").write_text(result.stderr)
    if result.returncode:
        raise RuntimeError(f"QUICK exited {result.returncode}; inspect {out}")
    log = (out / "ions.out").read_text()
    energy = check_output(log)
    record = {"scope": "Cu/Zn/water open-shell SCF tooling smoke only; not SOD3 or production parameters",
              "method": "UDFT B3LYP/3-21G", "charge": 4, "multiplicity": 2,
              "alpha_electrons": 33, "beta_electrons": 32, "total_energy_hartree": energy,
              "quick_sha256": hashlib.sha256(quick.read_bytes()).hexdigest(),
              "input_sha256": hashlib.sha256(INPUT.encode()).hexdigest(),
              "spin_contamination": "not assessed", "hessian_and_resp": "not assessed",
              "environment": "serial CPU, OMP_NUM_THREADS=1"}
    (out / "summary.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
