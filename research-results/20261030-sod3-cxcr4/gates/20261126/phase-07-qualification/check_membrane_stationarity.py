"""Assess fixed study-temperature windows on a pinned Phase 5 segment chain."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from openmm import app, unit
from scipy.stats import t

from membrane_observables import mapping, observables, split_leaflets
from phase5_membrane_preflight import preflight
from phase6_statistics import sampling_diagnostics
from study_attempt import TIMESTEP_FS, chain, read, require, sha


CRITERIA = Path(__file__).with_name("cxcr4-membrane-criteria-v1.json")
CRITERIA_PIN = "a693bb056b6d194b18e40a86c08ecd4099852b85625b144a0dbb7ac110ec15b2"


def frozen():
    require(sha(CRITERIA) == CRITERIA_PIN, "membrane criteria differ from the frozen version")
    return read(CRITERIA)


def window_test(rows, policy):
    n, block = policy["window_frames"], policy["block_frames"]
    margins = policy["absolute_drift_margins"]
    rows = rows[:2*n]
    if any(r["phosphorus_nearer_opposite_leaflet_mean"] > policy["maximum_opposite_leaflet_count"] for r in rows):
        return {"status": "inspection_required", "reason": "initial leaflet assignment crossed the opposite mean"}
    if len(rows) < 2*n:
        return {"status": "insufficient_sampling", "required_frames": 2*n, "available_frames": len(rows)}
    result = {}
    blocks = n // block
    critical = float(t.ppf(1-policy["family_error_probability"]/(4*len(margins)), blocks-1))
    for name, margin in margins.items():
        x = np.array([r[name] for r in rows], dtype=float).reshape(2,n)
        require(np.isfinite(x).all(), "nonfinite membrane data")
        sampling = [sampling_diagnostics(arm, policy["cadence_ps"]) for arm in x]
        enough = all(s["status"] == "estimated" and s["effective_frames"] >= policy["minimum_effective_frames"]
                     and s["inefficiency"] <= block*policy["maximum_inefficiency_per_block_fraction"] for s in sampling)
        means = x.reshape(2,blocks,block).mean(axis=2)
        ses = means.std(axis=1, ddof=1) / np.sqrt(blocks)
        radius = float(critical*ses.sum())
        difference = float(x[1].mean()-x[0].mean())
        if not enough or np.any(ses == 0):
            status = "insufficient_sampling"
        elif abs(difference)-radius > margin:
            status = "drift"
        elif radius > margin*policy["maximum_interval_radius_fraction"] or abs(difference)+radius > margin:
            status = "inconclusive"
        else:
            status = "within_margin"
        result[name] = {"status":status, "window_means":x.mean(axis=1).tolist(), "difference":difference,
                        "interval_radius":radius, "margin":margin, "sampling":sampling}
    statuses = {r["status"] for r in result.values()}
    combined = next(s for s in ("drift","insufficient_sampling","inconclusive","within_margin") if s in statuses)
    return {"status":combined, "channels":result, "evaluated_frames":2*n}


def frame_series(roots, reader, model, spec, dt, clock_tolerance):
    first = roots[0]
    topo = app.AmberPrmtopFile(str(first/"system.prmtop"))
    tm, selection_pin, phosphorus, pairs = mapping({"label":model,"topology_sha256":spec["inputs"]["topology"]["sha256"]},topo.topology)
    initial = app.AmberInpcrdFile(str(first/"system.inpcrd"))
    cell = np.asarray(initial.getBoxVectors().value_in_unit(unit.nanometer))
    q = np.asarray(initial.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    require(np.array_equal(cell,np.diag(cell.diagonal())), "unsupported initial cell")
    leaflets = split_leaflets(q[phosphorus,2], cell[2,2])
    indices = np.unique(np.concatenate([tm,phosphorus,*(v.ravel() for v in pairs.values())]))
    request = {"atoms":int(len(q)), "indices":indices.tolist()}
    tm, phosphorus = (np.searchsorted(indices, group) for group in (tm,phosphorus))
    pairs = {k:np.searchsorted(indices,v) for k,v in pairs.items()}
    rows = []
    with subprocess.Popen([reader,*(root/"segment.trr" for root in roots)], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, text=True) as proc:
        try:
            proc.stdin.write(json.dumps(request))
            proc.stdin.close()
            for i, line in enumerate(proc.stdout,1):
                frame = json.loads(line)
                step = i*spec["frame_every"]
                require(frame["step"] == step and abs(frame["time_ps"] - step*dt/1000) <= clock_tolerance,
                        "trajectory clock differs")
                positions = np.asarray(frame["positions_nm"])
                box = np.asarray(frame["box_nm"])
                require(positions.shape==(len(indices),3), "membrane selection differs")
                rows.append(dict(step=step, time_ps=frame["time_ps"], box_nm=box.tolist(),
                                 **observables(positions,box,tm,phosphorus,pairs,leaflets)))
            require(proc.wait()==0,"native TRR reader failed")
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    return rows,selection_pin


def assess(roots, terminal, reader, worker, start):
    policy = frozen()
    proof = chain(roots,terminal,worker)
    spec = read(roots[0]/"spec.json")
    require(spec["temperature_k"] in policy["temperatures_k"],"unexpected study temperature")
    model = preflight(roots[0]/"spec.json",start)
    dt = TIMESTEP_FS[spec["profile"]]
    rows,selection_pin = frame_series(roots,reader,model["model"],spec,dt,policy["clock_tolerance_ps"])
    require(len(rows)==proof["end"]//spec["frame_every"],"missing scheduled frames")
    structural = {"status":"ineligible_cadence"}
    if dt*spec["frame_every"] == 1000*policy["cadence_ps"]:
        structural = window_test(rows,policy)
    eligible = (spec["ensemble"] == "npt" and spec.get("target_host") == "rtx-pro-6000"
                and spec["backend"] == "strict-gpu" and dt == policy["timestep_fs"])
    return {"criteria_sha256":CRITERIA_PIN,"model":model["model"],"spec_sha256":model["spec_sha256"],
            "selection_sha256":selection_pin,"terminal_sha256":terminal,"reader_sha256":sha(reader),
            "worker_sha256":sha(worker),"target_k":spec["temperature_k"],"ensemble":spec["ensemble"],
            "backend":spec["backend"],"chain":proof,"frames":rows,"structural_screen":structural,
            "eligible_settings":eligible, "passed_engineering_membrane_screen":bool(
                eligible and proof["run_complete"] and structural["status"] == "within_margin")}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reader",required=True,type=Path)
    parser.add_argument("--worker",required=True,type=Path)
    parser.add_argument("--model-start",required=True,type=int,choices=(41001,41002))
    parser.add_argument("--terminal-sha256",required=True)
    parser.add_argument("segments",nargs="+",type=Path)
    args=parser.parse_args()
    result=assess(args.segments,args.terminal_sha256,args.reader.resolve(),args.worker.resolve(),args.model_start)
    print(json.dumps(result,indent=2,allow_nan=False))
    sys.exit(0 if result["passed_engineering_membrane_screen"] else 1)
