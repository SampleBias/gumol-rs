#!/usr/bin/env python3
"""Exercise the POPC adapter against five real, deliberately short CLI captures.

Run after building target/release/gumol. This is a workflow smoke test, not
an independently authenticated provenance or membrane validation.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from screen_popc_verified import assemble, read_export

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / "target/release/gumol"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(*args):
    result = subprocess.run([str(BINARY), "--output-format", "json", *map(str, args)],
                            capture_output=True, text=True, check=False)
    if result.returncode:
        raise RuntimeError(f"command failed: {args}\n{result.stdout}\n{result.stderr}")
    return json.loads(result.stdout)


def main():
    if not BINARY.is_file():
        raise RuntimeError("build target/release/gumol first")
    with tempfile.TemporaryDirectory(prefix="gumol-popc-real-capture-") as tmp:
        base = Path(tmp)
        floats = lambda values: "".join(f"{v:16.8E}" for v in values) + "\n"
        ints = lambda values: "".join(f"{v:8d}" for v in values) + "\n"
        fields = [("CHARGE", "5E16.8", floats([0., 0.])),
                  ("MASS", "5E16.8", floats([12., 12.])),
                  ("ATOM_TYPE_INDEX", "10I8", ints([1, 1])),
                  ("NONBONDED_PARM_INDEX", "10I8", ints([1])),
                  ("BOND_FORCE_CONSTANT", "5E16.8", floats([100.])),
                  ("BOND_EQUIL_VALUE", "5E16.8", floats([1.])),
                  ("BONDS_WITHOUT_HYDROGEN", "10I8", ints([0, 3, 1])),
                  ("LENNARD_JONES_ACOEF", "5E16.8", floats([0.])),
                  ("LENNARD_JONES_BCOEF", "5E16.8", floats([0.])),
                  ("AMBER_ATOM_TYPE", "20a4", "CT  CT  \n")]
        topology = "%FLAG TITLE\n%FORMAT(20a4)\ntest\n" + "".join(
            f"%FLAG {name}\n%FORMAT({fmt})\n{content}" for name, fmt, content in fields)
        (base / "system.prmtop").write_text(topology)
        (base / "system.inpcrd").write_text("bond\n       2\n  14.6000000 0.0 0.0  -14.2000000 0.0 0.0\n   0.0 0.0 0.0 0.0 0.0 0.0\n   30.0 30.0 30.0 90.0 90.0 90.0\n")
        selections = base / "selections.toml"
        selections.write_text("timestep = '0.1 fs'\nblock = '1 fs'\n[[selection]]\nname = 'bonded'\nindex = [0, 1]\n[[observable]]\nname = 'rg'\nkind = 'rg'\nselection = 'bonded'\n")
        manifest = {"schema_version": 1, "temperature_k": 303.15,
                    "leaflet_lipid_counts": [64, 64], "replicas": []}
        evidence = []
        for index in range(5):
            name = f"replica-{index}"
            input_file = base / f"{name}.toml"
            input_file.write_text(f"""[input]
version = 1
[[systems]]
amber_prmtop = 'system.prmtop'
amber_inpcrd = 'system.inpcrd'
velocities = {{init = '300 K', seed = {11 + index}}}
[[simulations]]
nsteps = 2
outputs = [{{type = 'Trajectory', file = '{name}.trr', frequency = 1}}]
[simulations.propagator]
type = 'MolecularDynamics'
timestep = '0.1 fs'
thermostat = {{type = 'CSVR', temperature = '300 K', timestep = 100, seed = {17 + index}}}
""")
            attempt, analysis = base / f"{name}-attempt", base / f"{name}-analysis"
            run("isolated-run", "--capture-final", "--run-id", name, "--attempt-id", "1", "--attempt", attempt, input_file)
            run("offline-analysis", "--attempt", attempt, "--selections", selections, "--output", analysis, "--whole-molecule-max-bond", "2.0")
            record_sha, analysis_sha = sha(attempt / "record.json"), sha(analysis / "record.json")
            # Keep the exact command's bytes; JSON is not an attestation.
            command = [str(BINARY), "--output-format", "json", "verified-cell-series", "--analysis", str(analysis),
                       "--record-sha256", record_sha, "--analysis-record-sha256", analysis_sha]
            completed = subprocess.run(command, capture_output=True, check=False)
            if completed.returncode:
                raise RuntimeError(completed.stdout.decode() + completed.stderr.decode())
            export = base / f"{name}.json"
            export.write_bytes(completed.stdout)
            export_sha = sha(export)
            source, frames, _ = read_export(export, export_sha)
            if len(frames) != 2 or source["record_sha256"] != record_sha or source["analysis_record_sha256"] != analysis_sha:
                raise AssertionError("real export did not preserve expected source and frames")
            manifest["replicas"].append({"id": name, "seed": 11 + index, "equilibration_end_ps": 0.,
                                         "cell_export": export.name, "cell_export_sha256": export_sha})
            evidence.append({"id": name, "frames": len(frames), "source_record_sha256": record_sha,
                             "analysis_record_sha256": analysis_sha, "export_sha256": export_sha})
        try:
            assemble(manifest, base)
        except ValueError as error:
            if "50 ns" not in str(error):
                raise
            rejection = str(error)
        else:
            raise AssertionError("short captures must fail the 50 ns screen")
        print(json.dumps({"status": "passed", "captures": evidence,
                          "short_trajectory_rejection": rejection,
                          "binary_sha256": sha(BINARY),
                          "test_script_sha256": sha(Path(__file__)),
                          "adapter_sha256": sha(Path(__file__).with_name("screen_popc_verified.py")),
                          "numeric_screen_sha256": sha(Path(__file__).with_name("screen_popc_area.py")),
                          "pins": "self-derived for smoke test; not independent authentication",
                          "membrane_gate": "not evaluated"}, indent=2))


if __name__ == "__main__":
    main()
