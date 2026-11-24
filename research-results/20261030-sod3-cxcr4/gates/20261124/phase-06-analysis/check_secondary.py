"""Compare all named secondary values and every per-atom fluctuation with a separate TRR decoder and fit."""
import argparse
import csv
import io
import json
from pathlib import Path
import struct
import sys
import tempfile

import numpy as np

from check_primary import CLOSE, HERE
from check_sod3_imaging import LABELS, PANEL, coordinates, dimer_sizes, wrapped_frame, write_frame
from phase6_core import analyze
from phase6_sites import PROTOCOL, ROOT, SOD, resolve
from study_attempt import canonical, digest, require, sha
from study_backup import backup_segments


def fields(path):
    values = {"MASS": [], "ATOMIC_NUMBER": []}
    with path.open() as lines:
        for line in lines:
            if line.startswith("%FLAG "):
                field = values.get(line.split()[1])
            elif not line.startswith("%") and field is not None:
                field.extend(line.split())
    return np.asarray(values["MASS"],float), np.asarray(values["ATOMIC_NUMBER"],int)


def decode(path, count):
    raw = path.read_bytes()
    head = struct.unpack_from(">13i", raw, 24)
    require(raw[12:24]==b"GMX_trn_file" and head[:11]==(0,0,36,0,0,0,0,12*count,12*count,0,count)
            and len(raw)==120+24*count, "unexpected single-frame TRR")
    xyz = np.frombuffer(raw,dtype=">f4",count=3*count,offset=120).astype(float).reshape(-1,3)*10
    box = np.frombuffer(raw,dtype=">f4",count=9,offset=84).astype(float).reshape(3,3).diagonal()*10
    return xyz,box


def surface(xyz,box,radii,site):
    rel = (xyz-xyz[site]+box/2)%box - box/2
    candidates = np.linalg.norm(rel,axis=1) < radii+radii[site]
    candidates[site] = False
    k=np.arange(512)
    y=1-(2*k+1)/512
    theta=(3-np.sqrt(5))*np.pi*k
    side=np.sqrt(1-y*y)
    sphere=radii[site]*np.column_stack([side*np.cos(theta),y,side*np.sin(theta)])
    exposed=np.ones(512,dtype=bool)
    for v,r in zip(rel[candidates],radii[candidates]):
        exposed &= np.linalg.norm(sphere-v,axis=1) >= r
    return float(4*np.pi*radii[site]**2*exposed.mean())


def compare(result, dirs, topology, selection, sites, known_core=None):
    ids=np.asarray(selection,dtype=int)-1
    mass,atomic=fields(topology)
    count=result["atoms"]
    require(len(mass)==len(atomic)==count and (atomic>0).all(),"invalid Amber fields")
    lookup={1:1.20,6:1.70,7:1.55,8:1.52,9:1.47,15:1.80,16:1.80,17:1.75}
    radii=np.array([lookup.get(int(z),2.)+1.4 for z in atomic])
    errors=dict(rg=0.,distance=0.,site_area=0.)
    fitted=[]
    positives={key:0 for key in sites["hbonds"]}
    require(len(result["frames"])==len(dirs),"wrong number of frames")
    for i,(row,d) in enumerate(zip(result["frames"],dirs)):
        xyz,box=decode(d/"segment.trr",count)
        def displacement(a,b):
            v=xyz[a-1]-xyz[b-1]
            return v-box*np.floor(v/box+0.5)
        pts=xyz[ids] if known_core is None else known_core[i]
        if i==0:
            target=pts-pts.mean(axis=0)
        mobile=pts-pts.mean(axis=0)
        u,_,vt=np.linalg.svd(mobile.T@target)
        u[:,-1]*=np.linalg.det(u@vt)
        fitted.append(mobile@u@vt)
        weights=mass[ids]
        rg=np.sqrt(np.average(np.sum((pts-np.average(pts,axis=0,weights=weights))**2,axis=1),weights=weights))
        actual=row["secondary"]
        errors["rg"]=max(errors["rg"],abs(actual["rg_angstrom"]-rg))
        for key,(a,b) in sites["distances"].items():
            errors["distance"]=max(errors["distance"],abs(actual["distances_angstrom"][key]-np.linalg.norm(displacement(a,b))))
        for key,(d,h,a) in sites["hbonds"].items():
            require([atomic[x-1] for x in (d,h,a)]==[7,1,8],"incorrect amide or carbonyl elements")
            v,w=displacement(d,h),displacement(a,h)
            angle=np.degrees(np.arccos(np.clip(v@w/(np.linalg.norm(v)*np.linalg.norm(w)),-1,1)))
            state=bool(np.linalg.norm(displacement(d,a))<=3.5 and angle>=120)
            require(actual["hbond_present"][key] is state,"hydrogen-bond state differs")
            positives[key]+=int(state)
        for key,index in sites["surfaces"].items():
            area=surface(xyz,box,radii,index-1)
            errors["site_area"]=max(errors["site_area"],abs(actual["site_area_angstrom2"][key]-area))
    summary=result["secondary"]
    observed=summary["rmsf_amber_index_angstrom"]
    require([r[0] for r in observed]==list(selection) and summary["frames"]==len(dirs),"RMSF order differs")
    rmsf=np.sqrt(np.var(fitted,axis=0).sum(axis=1))
    errors["rmsf"]=float(np.max(np.abs(rmsf-np.array([r[1] for r in observed]))))
    require(errors["rg"]<=0.01 and errors["rmsf"]<=0.01 and rmsf.max()>0.01 and
            errors["distance"]<=0.001 and errors["site_area"]<=1e-8,"secondary comparison failed: "+str(errors))
    require(summary["hbond_occupancy"]=={k:v/len(dirs) for k,v in positives.items()},"occupancy differs")
    return dict(frames=len(dirs),atoms=count,selected_atoms=len(ids),distance_pairs=len(sites["distances"]),
                triplets=len(positives),surface_sites=len(sites["surfaces"]),maximum_errors=errors,
                max_reference_rmsf_angstrom=float(rmsf.max()),occupancy=summary["hbond_occupancy"],
                trr_sha256=[sha(d/"segment.trr") for d in dirs],native_measurements_sha256=digest(canonical(result)))


def sod_case(reader, label, root, panel, mapping):
    import subprocess
    source=panel/label
    record=CLOSE["sod3_static"]["cases"][label]
    topo=source/"system.prmtop"
    crd=source/"solvent-relaxed.inpcrd"
    require(sha(topo)==mapping["topology_sha256"] and sha(crd)==record["files_sha256"][crd.name],"SOD3 inputs differ")
    table=csv.DictReader(io.StringIO((SOD/"atom-selections.tsv").read_text()),delimiter="\t")
    ids=[int(r[label]) for r in table if r["selection"]=="core_backbone"]
    (root/"selections").write_text("".join(f"{a}\n" for a in ids))
    require(sha(root/"selections")==mapping["selection_sha256"],"wrong SOD3 core")
    (root/"system.prmtop").symlink_to(topo.resolve())
    (root/"system.inpcrd").symlink_to(crd.resolve())
    for role in ("anchors","sites"):
        (root/(role+".json")).write_text(json.dumps(mapping[role]))
    points,box=coordinates(crd,record["atoms"])
    sizes=dimer_sizes(topo)
    points[:sum(sizes)]*=0.8
    moved=points.copy()
    moved[sizes[0]:sum(sizes),0]+=1.
    dirs=[root,root/"wrapped",root/"moved"]
    for i,d in enumerate(dirs,1):
        d.mkdir(exist_ok=True)
        (d/"attempt.json").write_text(json.dumps(dict(start=i-1,end=i)))
        xyz=points if i==1 else wrapped_frame(points if i==2 else moved,box,sizes)
        write_frame(d/"segment.trr",xyz,i,np.diag(box))
    result=json.loads(subprocess.check_output([reader,"1","1","--sod3-anchors",root/"anchors.json","--secondary",root/"sites.json",*dirs]))
    idx=np.array(ids)-1
    return compare(result,dirs,topo,ids,mapping["sites"],[points[idx],points[idx],moved[idx]])


def check(reader, backups, panel):
    from phase6_sites import MEM
    reader=reader.resolve(strict=True)
    cases,mappings={},{}
    panel_record=json.loads((MEM/"panel-readback.json").read_bytes())
    for name in sorted(panel_record["models"]):
        model,seed=name.rsplit("-",1)
        mappings[name]=resolve(model,int(seed))
    for label in LABELS:
        mappings[label]=resolve(label,None,panel)
        with tempfile.TemporaryDirectory() as tmp:
            cases[label]=sod_case(reader,label,Path(tmp),panel,mappings[label])
    for condition in ("physiologic","thermal"):
        pin=CLOSE["transfers"][condition]["terminal_record_sha256"]
        backup=backups/condition
        dirs=backup_segments(backup,pin)
        output=analyze(backup,pin,41002,dirs[0]/"worker",reader,secondary=True)
        ids=list(map(int,(dirs[0]/"selections").read_text().split()))
        cases[condition]=compare(output["measurements"],dirs,dirs[0]/"system.prmtop",ids,output["secondary_mapping"]["sites"])
        cases[condition]["terminal_sha256"]=pin
    return dict(schema_version=1,kind="phase6-secondary-development",production_replicas=0,cases=cases,mappings=mappings,
                numpy=np.__version__,protocol_sha256=sha(PROTOCOL),reader_sha256=sha(reader),check_sha256=sha(Path(__file__)),
                script_sha256={n:sha(ROOT/"scripts"/n) for n in ["phase6_core.py","phase6_sites.py"]})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reader",type=Path)
    parser.add_argument("backups",type=Path)
    parser.add_argument("--panel",type=Path,default=PANEL)
    args=parser.parse_args()
    print(json.dumps(check(args.reader,args.backups,args.panel),indent=2,allow_nan=False))
