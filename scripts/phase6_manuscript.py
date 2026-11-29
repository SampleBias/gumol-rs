"""Tables and interval figure for the four-construct manuscript design."""
from collections import Counter
import csv
import json
import os
from pathlib import Path
import tempfile

import numpy
import scipy

from phase6_design import CANDIDATES, CELL_FIELDS, DOCS, MANUSCRIPT, MANUSCRIPT_PIN, screen_rows
from phase6_sites import PROTOCOL as SECONDARY
from phase6_statistics import PROTOCOL as PRIMARY, candidate_contrast, joint_decisions, replica_table
from study_attempt import require, sha


def manuscript_report(rows, sources, evidence, pin):
    replicas = replica_table(rows, MANUSCRIPT)
    assignments = screen_rows(MANUSCRIPT)
    for key, row in replicas.items():
        row.update(sources.get(key, {}))
        row.update(evidence=evidence, input_sha256=pin,
                   velocity_seed=int(assignments[key]["velocity_seed"]),
                   thermostat_seed=int(assignments[key]["thermostat_seed"]))
        if row["status"] == "missing":
            row["reason"] = "replica absent from input"
        elif row.get("failed_gates"):
            row["reason"] = "failed qualification: " + ", ".join(row["failed_gates"])
    contrasts = {family: candidate_contrast(replicas, family, candidate) for family, candidate in CANDIDATES.items()}
    decisions = joint_decisions(contrasts)
    table = []
    for family, c in contrasts.items():
        failures = Counter(r["reason"] for r in replicas.values() if r["protein"] == family and r["status"] != "usable")
        if failures:
            c["reason"] = "; ".join(f"{count} × {reason}" for reason, count in sorted(failures.items()))
        table.append(dict(family=family, construct=CANDIDATES[family], evidence=evidence, input_sha256=pin, **c,
                          p_holm=decisions[family]["holm_p"], directional_support=decisions[family]["directional_support"]))
    withheld = [r["family"] for r in table if r["status"] != "assessable"]
    joint = dict(status="withheld" if withheld else "assessable", unassessable_families=withheld)
    result = dict(kind="phase6-manuscript-report-v1", design=MANUSCRIPT, evidence=evidence, input_sha256=pin,
                  matrix_sha256=MANUSCRIPT_PIN, amendment_sha256=sha(DOCS/"manuscript-amendment-v1.md"),
                  primary_protocol_sha256=sha(PRIMARY), secondary_protocol_sha256=sha(SECONDARY),
                  implementation_sha256={name: sha(Path(__file__).with_name(name)) for name in
                                         ("phase6_report.py", "phase6_manuscript.py", "phase6_statistics.py", "phase6_design.py")},
                  numpy=numpy.__version__, scipy=scipy.__version__, replicas=list(replicas.values()),
                  contrasts=table, joint_decision=joint)
    result["interval_figure"] = interval_figure(result)
    return result


def interval_figure(result):
    replicas = [dict(group=f"{r['protein']} {r['construct']}   {r['temperature_K']} K",
                     replicate=r["replicate"], mean=r["mean_angstrom"], input_sha256=r["input_sha256"])
                for r in result["replicas"] if r["status"] == "usable"]
    estimates = []
    for row in result["contrasts"]:
        if row["status"] == "assessable":
            p = row["p_holm"]
            label = "Holm p withheld" if p is None else f"Holm p = {p:.4g}"
            estimates.append(dict(group=f"{row['family']} {row['construct']}   ({label})",
                                  effect=row["effect_angstrom"], low=row["pointwise_95_angstrom"][0],
                                  high=row["pointwise_95_angstrom"][1], input_sha256=row["input_sha256"]))
    group = {"field": "group", "type": "nominal", "title": None, "sort": None, "axis": {"labelLimit": 330}}
    first = {"title": "Mean aligned core RMSD per planned replica", "width": 360,
             "height": 30 * len({r["group"] for r in replicas}),
             "data": {"values": replicas}, "mark": {"type": "point", "filled": True, "size": 40},
             "encoding": {"x": {"field": "mean", "type": "quantitative", "title": "Replica mean (Å)", "scale": {"zero": False}},
                          "y": group, "yOffset": {"field": "replicate", "type": "ordinal"}}}
    x = {"field": "effect", "type": "quantitative", "title": "Heat-response difference (Å)", "scale": {"zero": True}}
    second = {"title": "Variant minus reference heat response with pointwise 95% intervals", "width": 360,
              "height": {"step": 32}, "data": {"values": estimates},
              "layer": [{"data": {"values": [{}]}, "mark": {"type": "rule", "color": "#777", "strokeDash": [3, 3]},
                         "encoding": {"x": {"datum": 0, "type": "quantitative"}}},
                        {"mark": "rule", "encoding": {"y": group, "x": {**x, "field": "low"}, "x2": {"field": "high"}}},
                        {"mark": {"type": "point", "filled": True}, "encoding": {"y": group, "x": x}}]}
    def empty_panel(message):
        return {"width": 360, "height": 32, "data": {"values": [{}]}, "mark": {"type": "text", "text": message}}

    panels = [first if replicas else empty_panel("No usable replica measurements"),
              second if estimates else empty_panel("Neither contrast is assessable")]
    return {"$schema": "https://vega.github.io/schema/vega-lite/v5.json",
            "title": {"text": result["evidence"], "subtitle": [
                f"{len(replicas)} of 40 usable replicas · Joint decision {result['joint_decision']['status']}",
                "Input SHA-256 " + result["input_sha256"][:16]]}, "vconcat": panels, "spacing": 18}


def write_bundle(report, destination):
    try:
        import vl_convert
    except ImportError as exc:
        raise ValueError("PDF export requires vl-convert-python") from exc
    require(not os.path.lexists(destination), "report directory already exists")
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        work = Path(tmp) / "report"
        work.mkdir()
        for name, obj in (("report.json", report), ("figure.vl.json", report["interval_figure"])):
            (work/name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        for name, rows, fields in (
            ("replicas", report["replicas"], (*CELL_FIELDS, "role", "status", "reason", "mean_angstrom", "velocity_seed",
                        "thermostat_seed", "evidence", "input_sha256", "manifest_sha256", "measurement_sha256", "review_sha256",
                        "temporal_slope_angstrom_per_ps", "within_replica_variance_angstrom2")),
            ("contrasts", report["contrasts"], ("family", "construct", "status", "reason", "effect_angstrom",
                        "standard_error_angstrom", "degrees_of_freedom", "ci_low_angstrom", "ci_high_angstrom",
                        "p_raw", "p_holm", "directional_support", "evidence", "input_sha256"))):
            with (work/(name+".csv")).open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fields, extrasaction="ignore")
                writer.writeheader()
                for row in rows:
                    if "pointwise_95_angstrom" in row:
                        lo, hi = row["pointwise_95_angstrom"]
                        row = dict(row, ci_low_angstrom=lo, ci_high_angstrom=hi)
                    writer.writerow(row)
        (work/"figure.pdf").write_bytes(vl_convert.vegalite_to_pdf(report["interval_figure"], vl_version="5.21"))
        work.rename(destination)
