#!/usr/bin/env python3
"""Check all three villin trajectories and plot the first timing repeat."""
import argparse
import csv
import json
from pathlib import Path
import sys

import chemfiles
import numpy as np
from openmm import app, unit
import vl_convert

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "research-results/20261030-sod3-cxcr4"))
from summarize_trajectory import load_report
from validate_whole_molecule_numpy import align, sha256


def atom_ids(topology):
    return [(a.residue.index, a.residue.name, a.name) for a in topology.atoms()]


def check_run(work, run, indices, lengths):
    directory = work / f"run-{run['run']}"
    path = directory / "villin.trr"
    if sha256(path) != run["trajectory_sha256"]:
        raise ValueError(f"{path} differs from the timed trajectory")
    names, native, _ = load_report(directory / "backbone.dat")
    if names != ["calpha_rmsd"] or len(native) != 10:
        raise ValueError("expected ten native Cα RMSD measurements")
    rows = []
    with chemfiles.Trajectory(str(path)) as trajectory:
        if trajectory.nsteps != 10:
            raise ValueError(f"{path} must contain ten frames")
        for step, measurement in zip(range(20, 201, 20), native, strict=True):
            frame = trajectory.read()
            xyz = frame.positions
            time_ps = step * .001
            if (frame.step != step or abs(frame["time"] - time_ps) > 1e-7
                    or not np.isfinite(frame["time"]) or xyz.shape != (8867, 3)
                    or not np.isfinite(xyz).all()
                    or not np.allclose(frame.cell.lengths, lengths, atol=1e-4, rtol=0)
                    or not np.allclose(frame.cell.angles, 90., atol=1e-4, rtol=0)):
                raise ValueError(f"{path} has invalid step, time, positions or fixed box at step {step}")
            ca = xyz[indices]
            if np.any(np.linalg.norm(np.diff(ca, axis=0), axis=1) > 5):
                raise ValueError(f"{path} has a discontinuous Cα backbone at step {step}")
            if not rows:
                reference = ca.copy()
            rmsd = float(np.sqrt(np.square(align(ca, reference) - reference).sum(axis=1).mean()))
            native_step, native_ps, (native_rmsd,) = measurement
            if (native_step != step or abs(native_ps - time_ps) > 1e-7 or not np.isfinite(rmsd)
                    or abs(rmsd - native_rmsd) > 1e-4):
                raise ValueError(f"trajectory and native analysis disagree at step {step}")
            rows.append(dict(run=run["run"], step=step, time_ps=time_ps, rmsd_angstrom=native_rmsd,
                             trr_rmsd_angstrom=rmsd))
    return rows


def plot(path, rows):
    spec = {
        "$schema": "https://vega.github.io/schema/vega-lite/v5.json", "width": 505, "height": 245,
        "title": {"text": "Backbone motion of the villin headpiece",
                  "subtitle": "35 Cα atoms fitted to the first saved frame · CPU repeat 1 · 300 K target",
                  "anchor": "start", "offset": 15},
        "padding": 12, "data": {"values": rows},
        "mark": {"type": "line", "point": {"filled": True, "color": "#186e78"}, "color": "#186e78"},
        "encoding": {
            "x": {"field": "time_ps", "type": "quantitative", "title": "Simulation time (ps)",
                  "axis": {"values": [r["time_ps"] for r in rows], "format": ".2f"}},
            "y": {"field": "rmsd_angstrom", "type": "quantitative", "title": "Fitted Cα RMSD (Å)",
                  "scale": {"zero": True}}},
        "config": {"view": {"stroke": None}, "axis": {"gridColor": "#e5e7ea"}}}
    path.write_bytes(vl_convert.vegalite_to_png(spec, vl_version="5.21", scale=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="completed benchmark directory")
    work = parser.parse_args().output
    report = json.loads((work / "benchmark.json").read_text())
    for name in ("villin.prmtop", "villin.pdb", "frame0.inpcrd"):
        if sha256(work / name) != report["sha256"][name]:
            raise ValueError(f"{name} differs from benchmark input")
    ids = atom_ids(app.AmberPrmtopFile(str(work / "villin.prmtop")).topology)
    pdb = app.PDBFile(str(work / "villin.pdb"))
    indices = [i for i, (_, _, atom) in enumerate(ids) if atom == "CA"]
    if ids != atom_ids(pdb.topology) or len(ids) != 8867 or len(indices) != 35:
        raise ValueError("PDB and Amber atom order or villin Cα selection differs")
    lengths = pdb.topology.getUnitCellDimensions().value_in_unit(unit.angstrom)
    if [r["run"] for r in report["runs"]] != [1, 2, 3]:
        raise ValueError("expected three timed runs")
    rows = [row for run in report["runs"] for row in check_run(work, run, indices, lengths)]
    with (work / "rmsd.csv").open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    plot(work / "villin-rmsd.png", rows[:10])
    result = dict(status="passed", frames_read=len(rows), atoms=len(ids), protein_calpha=len(indices),
                  benchmark_sha256=sha256(work / "benchmark.json"),
                  output_sha256={name: sha256(work / name) for name in ("rmsd.csv", "villin-rmsd.png")},
                  first_time_ps=rows[0]["time_ps"], last_time_ps=rows[-1]["time_ps"],
                  repeat_1_final_rmsd_angstrom=rows[9]["rmsd_angstrom"],
                  max_readback_difference_angstrom=max(abs(r["rmsd_angstrom"] - r["trr_rmsd_angstrom"])
                                                       for r in rows),
                  rmsd_tolerance_angstrom=1e-4,
                  identical_trajectories=len({r["trajectory_sha256"] for r in report["runs"]}) == 1)
    (work / "readback.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
