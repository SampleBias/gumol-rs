#!/usr/bin/env python3
"""Independent source-assembled membrane forces and molecular volume weights."""
import argparse
import gc
import json
import math
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time

import numpy as np
import phase2
import phase2_geometry as geometry

ROOT=phase2.ROOT
RESEARCH=ROOT/'research-results/20261030-sod3-cxcr4'
BASE=ROOT/'dev_archive/generated/phase2-build'
PROTOCOL=RESEARCH/'gates/20261109/phase-02-build/membrane-trial-reference-protocol-v1.json'


def source_system(kind):
    import openmm as mm
    from openmm import app
    source=app.AmberPrmtopFile(str(BASE/'full-popc-source/popc-pairs-normalized.prmtop')).createSystem(
        nonbondedMethod=app.NoCutoff,constraints=None,rigidWater=False,removeCMMotion=False)
    if kind=='popc':return source
    pdb=app.PDBFile(str(RESEARCH/'gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb'))
    for residue in pdb.topology.residues():
        if residue.name=='NH2':residue.name='NHE'
    peptide=app.ForceField('amber14/protein.ff14SB.xml').createSystem(pdb.topology,
        nonbondedMethod=app.NoCutoff,constraints=None,rigidWater=False,removeCMMotion=False)
    retained=phase2.load_json((BASE/'walp-assembly-1/mapping.json').read_text())['retained_source_atom_indices']
    if peptide.getNumParticles()!=373 or retained!=sorted(set(retained)):raise ValueError('independent assembly map differs')
    result=mm.System();nb=mm.NonbondedForce();bond=mm.HarmonicBondForce();angle=mm.HarmonicAngleForce();torsion=mm.PeriodicTorsionForce()
    for system,selected,offset in [(peptide,list(range(373)),0),(source,retained,373)]:
        mapping={old:offset+new for new,old in enumerate(selected)}
        original=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
        for i in selected:
            result.addParticle(system.getParticleMass(i));nb.addParticle(*original.getParticleParameters(i))
        for i in range(original.getNumExceptions()):
            a,b,q,sigma,epsilon=original.getExceptionParameters(i)
            if int(a) in mapping and int(b) in mapping:nb.addException(mapping[int(a)],mapping[int(b)],q,sigma,epsilon)
        for force in system.getForces():
            if isinstance(force,mm.HarmonicBondForce):
                for i in range(force.getNumBonds()):
                    a,b,length,k=force.getBondParameters(i)
                    if int(a) in mapping and int(b) in mapping:bond.addBond(mapping[int(a)],mapping[int(b)],length,k)
            elif isinstance(force,mm.HarmonicAngleForce):
                for i in range(force.getNumAngles()):
                    a,b,c,theta,k=force.getAngleParameters(i)
                    if all(int(x) in mapping for x in (a,b,c)):angle.addAngle(mapping[int(a)],mapping[int(b)],mapping[int(c)],theta,k)
            elif isinstance(force,mm.PeriodicTorsionForce):
                for i in range(force.getNumTorsions()):
                    a,b,c,d,period,phase,k=force.getTorsionParameters(i)
                    if all(int(x) in mapping for x in (a,b,c,d)):torsion.addTorsion(*(mapping[int(x)] for x in (a,b,c,d)),period,phase,k)
            elif not isinstance(force,mm.NonbondedForce):raise ValueError('unsupported independent source force')
    for force in (nb,bond,angle,torsion):result.addForce(force)
    return result


def reference(kind,capture,output,grid):
    return reference_trials(source_system(kind),capture,output,grid)


def reference_trials(system,capture,output,grid):
    import openmm as mm
    from openmm import unit
    nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
    nb.setNonbondedMethod(mm.NonbondedForce.PME);nb.setCutoffDistance(1*unit.nanometer)
    nb.setPMEParameters(4.5/unit.nanometer,*grid);nb.setUseDispersionCorrection(True)
    nb.setUseSwitchingFunction(False);nb.setExceptionsUsePeriodicBoundaryConditions(True)
    bonds=[]
    for f in system.getForces():
        if isinstance(f,mm.HarmonicBondForce):
            for i in range(f.getNumBonds()):a,b,*_=f.getBondParameters(i);bonds.append((int(a),int(b)))
    if system.getNumParticles()!=capture['atoms']:raise ValueError('independent atom count differs')
    box=np.asarray(capture['trials'][0]['box_nm']);system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
    integrator=mm.VerletIntegrator(.001*unit.picosecond)
    gc.collect();context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
    def evaluate(q,cell,forces=False):
        context.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*cell[i]))*unit.nanometer for i in range(3)))
        context.setPositions(q*unit.nanometer)
        state=context.getState(getEnergy=True,getForces=forces)
        energy=state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        force=np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)) if forces else None
        if not math.isfinite(energy) or (forces and not np.isfinite(force).all()):raise ValueError('nonfinite reference')
        return energy,force
    checks=[];accepted=0;axes=set()
    for row in capture['trials']:
        q=np.asarray(row['positions_nm']);cell=np.asarray(row['box_nm']);scale=np.asarray(row['scale'])
        if q.shape!=(capture['atoms'],3) or not np.isfinite(q).all() or np.min(cell)<=2:raise ValueError('invalid trial state')
        whole,owners=geometry.whole_molecules(q,cell,bonds);count=int(np.max(owners))+1
        if count!=capture['molecules']:raise ValueError('molecule Jacobian count differs from independent graph')
        centroid=np.zeros((count,3));np.add.at(centroid,owners,whole);centroid/=np.bincount(owners)[:,None]
        current,force=evaluate(q,cell,True)
        if row['accepted']:
            old_q=whole+(centroid*(1/scale-1))[owners];old_cell=cell/scale;old,_=evaluate(old_q,old_cell)
            new=current;new_cell=cell;accepted+=1
        else:
            old=current;old_cell=cell;new_q=whole+(centroid*(scale-1))[owners];new_cell=cell*scale
            new,_=evaluate(new_q,new_cell)
        if abs(scale[2]-1)<1e-14 and abs(scale[0]-scale[1])<1e-14:axes.add('lateral')
        elif abs(scale[0]-1)<1e-14 and abs(scale[1]-1)<1e-14:axes.add('normal')
        else:raise ValueError('trial is not semi-isotropic')
        old_v=float(np.prod(old_cell));new_v=float(np.prod(new_cell));du=new-old
        if abs(old_v-row['old_volume_nm3'])>1e-9 or abs(new_v-row['proposed_volume_nm3'])>1e-9:raise ValueError('trial cell reconstruction differs')
        cost=(du+.0602214076*(new_v-old_v))/(.00831446261815324*303.15)-count*math.log(new_v/old_v)
        uniform=row['uniform'];decision=cost<=0 or uniform==0 or math.log(uniform)<-cost
        delta=np.abs(force-np.asarray(row['forces_kj_mol_nm']))
        np.savez_compressed(output/f"force-{row['step']}.npz",forces=force)
        checks.append({'step':row['step'],'energy_kj_mol':current,'energy_change':du,'cost':cost,
            'force_failures':int(np.sum(delta>.01+1e-4*np.abs(force))),'maximum_force_error':float(np.max(delta)),
            'energy_change_error':abs(du-row['energy_change_kj_mol']),'energy_change_limit':.01+1e-5*abs(du),
            'cost_error':abs(cost-row['cost']),'decision_matches':bool(decision)==row['accepted']})
    return {'checks':checks,'accepted':accepted,'proposal_axes':sorted(axes),'molecules':count,'platform':'Reference','grid':grid}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=['popc','walp'],required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path);parser.add_argument('--worker',choices=['coarse','fine'])
    parser.add_argument('--reference-mesh-followup',action='store_true');parser.add_argument('--reuse-native',type=Path)
    args=parser.parse_args();args.output=args.output.resolve();protocol=phase2.load_json(PROTOCOL.read_text())
    mesh_followup=PROTOCOL.with_name('membrane-trial-reference-mesh-followup-v1.json')
    if args.reference_mesh_followup:protocol['reference_grids']=phase2.load_json(mesh_followup.read_text())['reference_grids']
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,)*2)
        capture=phase2.load_json((args.output.parent/'native/capture.json').read_text())
        print(json.dumps(reference(args.kind,capture,args.output,protocol['reference_grids'][args.worker]),allow_nan=False));return 0
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'kind':args.kind,'runs':[]}
    try:
        if args.binary is None:raise ValueError('binary required')
        args.binary=args.binary.resolve()
        if args.kind=='walp':top=BASE/'walp-assembly-1/walp23-popc.prmtop';prep_path=BASE/'walp-refine-5/manifest.json'
        else:top=BASE/'full-popc-source/popc-pairs-normalized.prmtop';prep_path=BASE/'full-popc-continuous-9/manifest.json'
        prep=phase2.load_json(prep_path.read_text());coords=prep_path.parent/prep['measurements']['candidate_coordinates']
        if prep['status']!='constrained_minimization_screens_passed' or phase2.sha(coords)!=prep['measurements']['candidate_coordinates_sha256']:raise ValueError('preparation identity differs')
        files=[Path(__file__).resolve(),Path(phase2.__file__).resolve(),Path(geometry.__file__).resolve(),PROTOCOL,args.binary,
            ROOT/'examples/phase2_membrane_trials.rs',top,coords,prep_path,BASE/'full-popc-source/popc-pairs-normalized.prmtop',
            BASE/'walp-assembly-1/mapping.json',RESEARCH/'gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb',
            ROOT/'gumol-sim/src/md/monte_carlo_barostat.rs',ROOT/'gumol-sim/src/md/molecular_scaling.rs']
        if args.reference_mesh_followup:files.append(mesh_followup)
        prior=None
        if args.reuse_native is not None:
            prior=args.reuse_native.resolve();previous=phase2.load_json((prior/'manifest.json').read_text())
            if previous['kind']!=args.kind or any(previous['input_sha256'].get(str(p))!=phase2.sha(p) for p in [args.binary,top,coords,ROOT/'examples/phase2_membrane_trials.rs']):raise ValueError('native reuse producer/settings identity differs')
            files.extend([prior/'manifest.json',prior/'native/capture.json',prior/'native/constraints.jsonl'])
        from openmm import app
        files.append(Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml')
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        env=dict(os.environ,RAYON_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        def run(command,path,timeout):
            path.mkdir()
            start=time.monotonic()
            with (path/'stdout').open('x') as out,(path/'stderr').open('x') as err:
                child=subprocess.Popen(command,env=env,stdout=out,stderr=err)
                while True:
                    pid,status,usage=os.wait4(child.pid,os.WNOHANG)
                    if pid:break
                    if time.monotonic()-start>timeout:child.kill();_,status,usage=os.wait4(child.pid,0);break
                    time.sleep(.1)
            child.returncode=os.waitstatus_to_exitcode(status)
            report['runs'].append({'label':path.name,'exit_code':child.returncode,'seconds':time.monotonic()-start,'peak_rss_kib':usage.ru_maxrss})
            if child.returncode:raise ValueError(f'{path.name} failed; see retained stderr')
        native=args.output/'native'
        if prior is None:run([str(args.binary),str(top),str(coords),str(native)],native,protocol['native_wall_limit_seconds'])
        else:
            shutil.copytree(prior/'native',native)
            for name in ['capture.json','constraints.jsonl']:
                if phase2.sha(prior/'native'/name)!=phase2.sha(native/name):raise ValueError('native reuse bytes differ')
            if phase2.sha(native/'constraints.jsonl')!=previous['geometry']['sha256']:raise ValueError('prior native geometry changed')
            report['native_reused_from']=str(prior)
        capture=phase2.load_json((native/'capture.json').read_text())
        if capture['completed_steps']!=8 or len(capture['trials'])!=8 or [r['step'] for r in capture['trials']]!=list(range(1,9)):raise ValueError('incomplete capture')
        report['geometry']=phase2.verify_history(native/'constraints.jsonl',8)
        refs={}
        for level in ['coarse','fine']:
            path=args.output/level
            command=[sys.executable,str(Path(__file__).resolve()),'--kind',args.kind,'--output',str(path),'--worker',level]
            if args.reference_mesh_followup:command.append('--reference-mesh-followup')
            run(command,path,protocol['reference_wall_limit_seconds'])
            refs[level]=phase2.load_json((path/'stdout').read_text())
        fine=refs['fine'];convergence=[]
        for a,b in zip(refs['coarse']['checks'],fine['checks']):
            af=np.load(args.output/'coarse'/f"force-{a['step']}.npz")['forces'];bf=np.load(args.output/'fine'/f"force-{b['step']}.npz")['forces']
            convergence.append({'step':a['step'],'force_failures':int(np.sum(np.abs(af-bf)>.001+1e-5*np.abs(bf))),
                'energy_change_error':abs(a['energy_change']-b['energy_change']),'energy_change_limit':.001+1e-6*abs(b['energy_change'])})
        report.update(reference=fine,reference_convergence=convergence)
        passed=all(c['force_failures']==0 and c['energy_change_error']<=c['energy_change_limit'] and c['cost_error']<=.001 and c['decision_matches'] for c in fine['checks'])
        passed=passed and all(c['force_failures']==0 and c['energy_change_error']<=c['energy_change_limit'] for c in convergence)
        passed=passed and 0<fine['accepted']<8 and fine['proposal_axes']==['lateral','normal']
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('source changed during reference comparison')
        report['status']='passed_conditional_trial_checks' if passed else 'unresolved_numerical_or_coverage_screens'
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ['status','failure','runs','reference']},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
