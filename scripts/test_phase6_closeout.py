import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from phase6_report import report
from phase6_screen import MATRIX, MATRIX_PIN, pinned, read_screen
from phase6_sites import MAPPINGS, resolve
from phase6_statistics import sampling_diagnostics
from study_attempt import canonical, sha


class CloseoutTests(unittest.TestCase):
    def test_sod3_screen_uses_pinned_archived_mappings(self):
        for model in ("SOD3_reference", "SOD3_C195S_mature", "SOD3_R213G_mature", "SOD3_N180A_R186A_mature"):
            mapping = resolve(model)
            self.assertEqual(mapping["model"], model)
            self.assertEqual(len(mapping["sites"]["distances"]), 34)
            self.assertEqual(set(mapping["anchors"]), {"a193_b101", "d193_c157"})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"changed.json"
            path.write_bytes(MAPPINGS.read_bytes() + b" ")
            with patch("phase6_sites.MAPPINGS", path), self.assertRaisesRegex(ValueError, "digest"):
                resolve("SOD3_reference")
            with self.assertRaises(FileNotFoundError):
                resolve("SOD3_reference", panel=Path(tmp))

    def test_autocorrelation_matches_direct_lag_sums(self):
        series=[.1*i if i<32 else .1*(63-i) for i in range(64)]
        actual=sampling_diagnostics(series)
        mean=sum(series)/len(series)
        x=[v-mean for v in series]
        def cov(lag):
            return sum(x[i]*x[i+lag] for i in range(len(x)-lag))
        total=0
        for i in range(1,32,2):
            c=(cov(i)+cov(i+1))/cov(0)
            if c<=0: break
            total+=c
        self.assertAlmostEqual(actual["inefficiency"],1+2*total,places=12)
        self.assertAlmostEqual(actual["effective_frames"],64/(1+2*total),places=12)
        self.assertAlmostEqual(actual["correlation_time_ps"],5*(1+2*total),places=12)
        self.assertEqual(sampling_diagnostics([.1]*20)["status"],"constant")

    def test_report_retains_failures_and_refuses_wrong_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"index.json"
            cell=dict(protein="CXCR4",construct="E343D",temperature_K="310.15",replicate=2)
            data=dict(kind="phase6-rehearsal-index-v1",replicas=[dict(cell=cell,state="failed",reason="interrupted")])
            p.write_bytes(canonical(data))
            output=report(p,sha(p))
            self.assertEqual(len(output["replicas"]),80)
            self.assertEqual(sum(x["status"]=="missing" for x in output["replicas"]),79)
            self.assertEqual([r["reason"] for r in output["replicas"] if r["status"]=="failed"],["interrupted"])
            self.assertEqual(output["interval_figure"]["data"]["values"],[])
            self.assertTrue(all(c["status"]=="incomplete_family" for c in output["decisions"].values()))
            with self.assertRaisesRegex(ValueError,"digest"):
                report(p,"0"*64)
            m=Path(tmp)/"data.json"
            m.write_bytes(canonical(dict(kind="phase6-measured-rehearsal-v1",cell=cell)))
            data.update(kind="phase6-screen-index-v1",replicas=[dict(cell=cell,state="complete",
                        measurement={"path":m.name,"sha256":sha(m)})])
            p.write_bytes(canonical(data))
            with self.assertRaisesRegex(ValueError,"origin"):
                report(p,sha(p))

    def test_screen_identity_and_staged_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            p=root/"manifest.json"
            p.write_bytes(canonical({"kind":"phase6-engineering-backbone-rmsd"}))
            with self.assertRaisesRegex(ValueError,"digest"):
                read_screen(p,"0"*64,root/"unused")
            with self.assertRaisesRegex(ValueError,"protocol"):
                read_screen(p,sha(p),root/"unused")
            with self.assertRaisesRegex(ValueError,"digest"):
                pinned(root,dict(path=p.name,sha256="0"*64),root/"staged")

    def test_real_screen_rejects_mixed_lineage_and_rehearsal_origin(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            def write(name, data):
                p=root/name
                p.write_bytes(canonical(data))
                return {"path":name,"sha256":sha(p)}
            cell=dict(protein="CXCR4",construct="E343D",temperature_K="310.15",replicate=2)
            with MATRIX.open() as stream:
                row=next(r for r in csv.DictReader(stream) if r["stage"]=="screen" and all(r[k]==str(v) for k,v in cell.items()))
            topo=write("top",{})
            selection=write("ids",[1,2,3])
            crd=write("coord",[])
            mapping=dict(topology_sha256=topo["sha256"],selection_sha256=selection["sha256"],anchors=None,sites={})
            origin=dict(kind="phase6-equilibration-release-v1",cell=cell,accepted=True,coordinates_sha256=crd["sha256"],
                        topology_sha256=topo["sha256"])
            eq=write("eq",origin)
            trr=write("trr",[])
            record=dict(kind="phase6-screen-segment-v1",cell=cell,equilibration_sha256=eq["sha256"],
                        trr_sha256=trr["sha256"],previous_record_sha256="f"*64,start=0,end=5000)
            m=dict(kind="phase6-post-equilibration-screen-v1",cell=cell,ensemble="fixed-cell-nvt",timestep_fs=2,
                   frame_every=5000,matrix_sha256=MATRIX_PIN,topology=topo,selection=selection,coordinates=crd,
                   equilibration=eq,velocity_seed=int(row["velocity_seed"]),thermostat_seed=int(row["thermostat_seed"]),
                   segments=[dict(record=write("record",record),trr=trr)])
            def rejected(reason):
                entry=write("manifest",m)
                with patch("phase6_screen.resolve",return_value=mapping), self.assertRaisesRegex(ValueError,reason):
                    read_screen(root/"manifest",entry["sha256"],root/"top")
            rejected("lineage")
            record["previous_record_sha256"]=None
            m["segments"][0]["record"]=write("record",record)
            rejected("incomplete")
            origin["kind"]="phase6-synthetic-origin-v1"
            m["equilibration"]=write("eq",origin)
            rejected("equilibration record")
            m["velocity_seed"]+=1
            rejected("random stream")
