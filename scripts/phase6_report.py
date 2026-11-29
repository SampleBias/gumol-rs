#!/usr/bin/env python3
"""Generate replica and contrast tables and a portable Vega-Lite interval plot from pinned Phase 6 evidence."""
import argparse
import json
import math
from pathlib import Path
import sys

from phase6_design import CELL_FIELDS, DESIGNS, LEGACY, MANUSCRIPT, check_assignment, design_option
from phase6_sites import PROTOCOL
from phase6_statistics import GATES, aggregate, panel
from study_attempt import digest, load_json, require, sha


def load_pinned(path, pin):
    raw=path.read_bytes()
    require(digest(raw)==pin, f"report input digest differs for {path}")
    return load_json(raw)


def identity(row):
    return row["protein"],row["construct"],row["temperature_K"],row["replicate"]


def secondary_summary(run):
    measurements = run["measurements"]
    frames = measurements["frames"]
    total = len(frames)
    require(total == measurements["secondary"]["frames"] == 2000, "wrong secondary frame count")
    definition = run["mapping"]["sites"]
    mapped = {"distances_angstrom":"distances","site_area_angstrom2":"surfaces","hbond_present":"hbonds"}
    sums = {metric:{k:0. for k in definition[role]} for metric,role in mapped.items()}
    gyration = []
    for frame in frames:
        values = frame["secondary"]
        rg = values["rg_angstrom"]
        require(type(rg) in (int,float) and math.isfinite(rg) and rg >= 0, "invalid radius of gyration")
        gyration.append(rg)
        for metric, names in sums.items():
            require(set(values[metric]) == set(names), "secondary column differs from the site map")
            for key, v in values[metric].items():
                if metric == "hbond_present":
                    require(type(v) is bool, "invalid hydrogen-bond state")
                else:
                    require(type(v) in (int,float) and math.isfinite(v) and v >= 0, "invalid secondary value")
                names[key] += v
    means = {k:{name:s/total for name,s in values.items()} for k,values in sums.items()}
    require(means["hbond_present"] == measurements["secondary"]["hbond_occupancy"], "occupancy differs from frame states")
    rmsf = measurements["secondary"]["rmsf_amber_index_angstrom"]
    require(len(rmsf) == measurements["selected_atoms"] and len({r[0] for r in rmsf}) == len(rmsf)
            and all(type(i) is int and 1 <= i <= measurements["atoms"] and math.isfinite(v) and v >= 0 for i,v in rmsf),
            "invalid RMSF table")
    selected_bytes = "".join(f"{i}\n" for i,_ in rmsf).encode()
    require(digest(selected_bytes) == run["mapping"]["selection_sha256"], "RMSF selection order differs")
    return dict(mean_rg_angstrom=math.fsum(gyration)/total,mean_distances_angstrom=means["distances_angstrom"],
                mean_site_area_angstrom2=means["site_area_angstrom2"],hbond_occupancy=means["hbond_present"],
                rmsf_amber_index_angstrom=rmsf)


def measured(data, base, rehearsal, design):
    rows, sources = [], {}
    for item in data["replicas"]:
        cell=item["cell"]
        if design == MANUSCRIPT and any(k in item for k in ("matrix_sha256", "velocity_seed", "thermostat_seed")):
            check_assignment({"matrix_sha256": data["matrix_sha256"], **item}, cell, design)
        if item["state"]=="failed":
            rows.append(dict(**cell,state="failed",reason=item["reason"]))
            continue
        require(item["state"]=="complete","unknown recorded attempt state")
        file=item["measurement"]
        run=load_pinned(base/file["path"],file["sha256"])
        require(run["kind"]==("phase6-measured-rehearsal-v1" if rehearsal else "phase6-measured-screen-v1")
                and run["cell"]==cell and run["protocol_sha256"]==sha(PROTOCOL),
                "wrong measurement origin, protocol or replica")
        origin=item["manifest"]
        manifest=load_pinned(base/origin["path"],origin["sha256"])
        require(run["manifest_sha256"]==origin["sha256"] and run["source"]==manifest and manifest["cell"]==cell
                and manifest["kind"]==("phase6-screen-rehearsal-v1" if rehearsal else "phase6-post-equilibration-screen-v1"),
                "measurement differs from its pinned source manifest")
        if design == MANUSCRIPT or "matrix_sha256" in run:
            require(run.get("matrix_sha256") == DESIGNS[design][1], "measurement matrix differs from selected design")
        check_assignment(manifest, cell, design)
        release=item["review"]
        review=load_pinned(base/release["path"],release["sha256"])
        require(review["kind"]==("phase6-synthetic-review-v1" if rehearsal else "phase6-screen-review-v1")
                and review["cell"]==cell and review["measurement_sha256"]==file["sha256"]
                and set(review["gates"])==GATES,"wrong review identity")
        source=dict(measurement_sha256=file["sha256"],manifest_sha256=origin["sha256"],review_sha256=release["sha256"])
        source["secondary"] = secondary_summary(run)
        sources[identity(cell)]=source
        frames=[[f["step"],f["time_ps"],f["rmsd_angstrom"]] for f in run["measurements"]["frames"]]
        rows.append(dict(**cell,state="complete",gates=review["gates"],frames=frames))
    return rows, sources


def report(path, pin, design=LEGACY):
    data = load_pinned(path, pin)
    require(isinstance(data["replicas"], list), "expected a list of replica records")
    matrix_pin = DESIGNS[design][1]
    if design == MANUSCRIPT or "matrix_sha256" in data:
        require(data.get("matrix_sha256") == matrix_pin, "report matrix differs from selected design")
    synthetic = data["kind"] == "phase6-synthetic-screen-v1"
    if synthetic:
        label = "Synthetic statistics exercise"
        rows, sources = data["replicas"], {}
        if design == MANUSCRIPT:
            for row in rows:
                cell = {key: row[key] for key in CELL_FIELDS}
                check_assignment({"matrix_sha256": matrix_pin, **row}, cell, design)
    else:
        rehearsal = data["kind"] == "phase6-rehearsal-index-v1"
        require(rehearsal or data["kind"] == "phase6-screen-index-v1", "unknown reporting input")
        label = "Synthetic trajectory rehearsal" if rehearsal else "Post-equilibration screen"
        rows, sources = measured(data, path.parent, rehearsal, design)
    if design == MANUSCRIPT:
        from phase6_manuscript import manuscript_report
        return manuscript_report(rows, sources, label, pin)
    result = panel(data) if synthetic else aggregate(rows)
    for row in result["replicas"]:
        row.update(sources.get(identity(row), {}))
    contrasts=[]
    decisions={}
    for family,record in result["families"].items():
        decisions[family]=dict(status=record["status"],selected=record["demonstration_lead"])
        for construct,c in record["contrasts"].items():
            entry=dict(family=family,construct=construct,status=c["status"], evidence=label)
            for key,val in c.items():
                if key!="eligible_in_demonstration":
                    entry[key]=val
            if "eligible_in_demonstration" in c:
                entry["eligible"]=c["eligible_in_demonstration"]
            contrasts.append(entry)
    points=[dict(label=r["family"]+" "+r["construct"],effect=r["effect_angstrom"],
                 low=r["pointwise_95_angstrom"][0],high=r["pointwise_95_angstrom"][1])
            for r in contrasts if r["status"]=="assessable"]
    figure={"$schema":"https://vega.github.io/schema/vega-lite/v5.json","width":460,"height":{"step":40},
            "title":{"text":label,"subtitle":["Heat-response interaction and pointwise 95% intervals",
                    "Source SHA-256 "+pin[:16]]},"data":{"values":points},"encoding":{"y":{"field":"label","type":"nominal","title":None}},
            "layer":[{"mark":"rule","encoding":{"x":{"field":"low","type":"quantitative","title":"Interaction (Å)","scale":{"zero":True}},
                                                 "x2":{"field":"high"}}},
                     {"mark":{"type":"point","filled":True},"encoding":{"x":{"field":"effect","type":"quantitative"}}}]}
    return dict(kind="phase6-analysis-report-v1",evidence=label,input_sha256=pin,protocol_sha256=sha(PROTOCOL),
                primary_protocol_sha256=result["protocol_sha256"],matrix_sha256=result["matrix_sha256"],
                statistics_sha256=result["implementation_sha256"],reporter_sha256=sha(Path(__file__)),
                numpy=result["numpy"],scipy=result["scipy"],replicas=result["replicas"],contrasts=contrasts,
                decisions=decisions,interval_figure=figure)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--sha256",required=True)
    design_option(parser)
    parser.add_argument("--output-dir", type=Path, help="write manuscript tables and figure in a new directory")
    args=parser.parse_args()
    try:
        if args.output_dir and args.design != MANUSCRIPT:
            parser.error("--output-dir requires --design manuscript-v1")
        result = report(args.input, args.sha256, args.design)
        if args.output_dir:
            from phase6_manuscript import write_bundle
            write_bundle(result, args.output_dir)
        print(json.dumps(result, allow_nan=False))
    except (ValueError,TypeError,KeyError,OSError) as exc:
        sys.exit(str(exc))
