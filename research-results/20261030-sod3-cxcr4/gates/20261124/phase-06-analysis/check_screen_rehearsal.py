"""Replay two verified engineering geometries on the 2,000-frame grid, with explicit synthetic provenance."""
import argparse
import csv
import json
from pathlib import Path
import struct
import sys
import tempfile

from check_primary import CLOSE, HERE
sys.path.insert(0,str(HERE.parents[4]/"scripts"))
from phase6_screen import MATRIX, MATRIX_PIN, read_screen
from study_attempt import canonical, require, sha
from study_backup import backup_segments, verify_backup


def replay(backup, reader, output):
    pin = CLOSE["transfers"]["physiologic"]["terminal_record_sha256"]
    require(verify_backup(backup,pin)["run_complete"], "incomplete source backup")
    source = backup_segments(backup,pin)
    require(len(source)==2, "expected two source frames")
    def entry(path):
        return {"path":str(path.relative_to(work)),"sha256":sha(path)}
    def store(path, data):
        path.write_bytes(canonical(data))
        return entry(path)
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        first=source[0]
        for name in ("system.prmtop","system.inpcrd","selections"):
            (work/name).symlink_to((first/name).resolve())
        cell=dict(protein="CXCR4",construct="E343D",temperature_K="310.15",replicate=2)
        with MATRIX.open() as stream:
            matrix_row=next(r for r in csv.DictReader(stream) if r["stage"]=="screen" and all(r[k]==str(v) for k,v in cell.items()))
        manifest=dict(velocity_seed=int(matrix_row["velocity_seed"]),thermostat_seed=int(matrix_row["thermostat_seed"]),kind="phase6-screen-rehearsal-v1",ensemble="fixed-cell-nvt",cell=cell,model_start=41002,
                      frame_every=5000,timestep_fs=2,matrix_sha256=MATRIX_PIN,topology=entry(work/"system.prmtop"),
                      coordinates=entry(work/"system.inpcrd"),selection=entry(work/"selections"),segments=[])
        manifest["equilibration"]=store(work/"origin.json",dict(kind="phase6-synthetic-origin-v1",cell=cell,
                accepted=True,coordinates_sha256=manifest["coordinates"]["sha256"],topology_sha256=manifest["topology"]["sha256"]))
        raw=[(p/"segment.trr").read_bytes() for p in source]
        count=266962
        for data in raw:
            require(struct.unpack_from(">13i",data,24)[:11] == (0,0,36,0,0,0,0,12*count,12*count,0,count)
                    and len(data)==120+24*count,"unexpected TRR fixture")
        for segment in range(2):
            path=work/f"part-{segment}.trr"
            with path.open("wb") as stream:
                for i in range(1000*segment+1,1000*segment+1001):
                    data=raw[(i-1)%2]
                    stream.write(data[:24])
                    stream.write(struct.pack(">13i2f",0,0,36,0,0,0,0,12*count,0,0,count,i*5000,0,i*10.,0.))
                    stream.write(memoryview(data)[84:120+12*count])
            trr=entry(path)
            record=store(work/f"record-{segment}.json",dict(kind="phase6-synthetic-segment-v1",cell=cell,
                    equilibration_sha256=manifest["equilibration"]["sha256"],trr_sha256=trr["sha256"],
                    previous_record_sha256=manifest["segments"][-1]["record"]["sha256"] if segment else None,
                    start=segment*5_000_000,end=(segment+1)*5_000_000))
            manifest["segments"].append(dict(record=record,trr=trr))
        loc=work/"manifest.json"
        result=read_screen(loc,store(loc,manifest)["sha256"],reader)
        frames=result["measurements"]["frames"]
        require(result["kind"]=="phase6-measured-rehearsal-v1" and len(frames)==2000, "invalid rehearsal output")
        for i, frame in enumerate(frames):
            reference=frames[i%2]
            require(frame["step"]==(i+1)*5000 and frame["time_ps"]==(i+1)*10 and
                    frame["rmsd_angstrom"]==reference["rmsd_angstrom"] and frame["secondary"]==reference["secondary"],
                    "rehearsal clock, reference or geometry differs")
        require(frames[1]["rmsd_angstrom"]>0.01,"moving control was lost")
        output.write_bytes(canonical(result))
        return dict(kind=result["kind"],frames=len(frames),segments=2,atoms=count,source_terminal_sha256=pin,
                    segment_trr_sha256=[s["trr"]["sha256"] for s in manifest["segments"]],
                    rmsd_alternating_angstrom=[f["rmsd_angstrom"] for f in frames[:2]],
                    result_sha256=sha(output),reader_sha256=result["reader_sha256"],production_replicas=0)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("backup","reader","output"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    print(json.dumps(replay(args.backup,args.reader,args.output),indent=2))
