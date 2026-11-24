"""Compare the generated reporting tables and figure data with the frozen synthetic contrasts and an actual rehearsal receipt."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

from check_primary import HERE
sys.path.insert(0,str(HERE.parents[4]/"scripts"))
from phase6_report import report
from study_attempt import canonical, require, sha
from test_phase6_statistics import synthetic_screen


def check(measurement,figure):
    prior=json.loads((HERE/"synthetic-reference.json").read_bytes())
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        data=root/"synthetic.json"
        data.write_text(json.dumps(synthetic_screen(),separators=(",",":"),allow_nan=False)+"\n")
        require(sha(data)==prior["input_sha256"],"screen fixture differs from archived source")
        synthetic=report(data,sha(data))
        points=synthetic["interval_figure"]["data"]["values"]
        require(len(points)==4 and len(synthetic["replicas"])==80 and len(synthetic["contrasts"])==4,"incomplete plot or table")
        for c,point in zip(synthetic["contrasts"],points):
            ref=prior["families"][c["family"]]["contrasts"][c["construct"]]
            for field in ("effect_angstrom","p_raw","p_holm","pointwise_95_angstrom","bootstrap_95_angstrom"):
                require(c[field]==ref[field],f"changed synthetic contrast {field}")
            require(point["low"]==ref["pointwise_95_angstrom"][0] and point["high"]==ref["pointwise_95_angstrom"][1]
                    and point["effect"]==ref["effect_angstrom"] and point["label"]==c["family"]+" "+c["construct"],
                    "figure and verified table differ")
        figure.write_text(json.dumps(synthetic["interval_figure"],indent=2,allow_nan=False)+"\n")
        def store(name, data):
            p=root/name
            p.write_bytes(canonical(data))
            return dict(path=name,sha256=sha(p))
        run=json.loads(measurement.read_bytes())
        cell=run["cell"]
        source=store("source.json",run["source"])
        measure=dict(path=str(measurement.resolve()),sha256=sha(measurement))
        review=store("review.json",dict(kind="phase6-synthetic-review-v1",cell=cell,measurement_sha256=measure["sha256"],
                     gates=dict(model=False,sampling=False,chemistry=False,safety=False)))
        item=dict(cell=cell,state="complete",measurement=measure,manifest=source,review=review)
        index=store("index.json",dict(kind="phase6-rehearsal-index-v1",replicas=[item,dict(cell=dict(cell,replicate=1),
                        state="failed",reason="deliberate failed-input control")]))
        measured=report(root/index["path"],index["sha256"])
        row=next(r for r in measured["replicas"] if "measurement_sha256" in r)
        rmsd=run["measurements"]["frames"][1]["rmsd_angstrom"]
        require(row["failed_gates"]==["chemistry","model","safety","sampling"] and row["status"]=="unassessable"
                and abs(row["mean_angstrom"]-rmsd/2)<1e-12 and all(abs(v-rmsd/2)<1e-12 for v in row["block_means_angstrom"])
                and len(row["secondary"]["rmsf_amber_index_angstrom"])==592, "rehearsal aggregate differs")
        counts={s:sum(r["status"]==s for r in measured["replicas"]) for s in ("unassessable","failed","missing")}
        require(counts=={"unassessable":1,"failed":1,"missing":78} and measured["interval_figure"]["data"]["values"]==[],
                "unexpected rankable rehearsal evidence")
        return dict(kind="phase6-development-report-check-v1",production_replicas=0,synthetic_input_sha256=sha(data),
                    archived_contrasts_sha256=sha(HERE/"synthetic-reference.json"),synthetic_replicas=80,
                    verified_contrasts=len(points),figure_sha256=sha(figure),rehearsal_replica_states=counts,
                    rehearsal_measurement_sha256=measure["sha256"],rehearsal_manifest_sha256=source["sha256"],
                    rehearsal_mean_angstrom=row["mean_angstrom"],rehearsal_block_means_angstrom=row["block_means_angstrom"],
                    reporter_sha256=measured["reporter_sha256"],statistics_sha256=measured["statistics_sha256"],
                    check_sha256=sha(Path(__file__)),numpy=measured["numpy"],scipy=measured["scipy"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurement",type=Path)
    parser.add_argument("figure",type=Path)
    args=parser.parse_args()
    print(json.dumps(check(args.measurement,args.figure),indent=2))
