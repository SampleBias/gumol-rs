#!/usr/bin/env python3
"""Fresh full-membrane assembly and constrained minimization attempts."""
import argparse
import contextlib
import gc
import io
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import phase2
import phase2_geometry as geometry

ROOT=phase2.ROOT
RESEARCH=ROOT/'research-results/20261030-sod3-cxcr4'
PROTOCOL=RESEARCH/'gates/20261109/phase-02-build/membrane-preparation-protocol-v1.json'
SCAFFOLD=RESEARCH/'gates/20261108/phase-02-engine/walp23-cleaned-scaffold.pdb'


def assembly(args):
    sys.path.insert(0,str(RESEARCH))
    import assemble_walp23_popc as build
    build.OUT=args.output
    build.PEPTIDE=SCAFFOLD
    build.bounded.AMBER=args.topology
    build.bounded.CRD=args.coordinates
    with contextlib.redirect_stdout(io.StringIO()) as output:build.prepare()
    return phase2.load_json(output.getvalue())


def minimize(args,protocol):
    import numpy as np
    import openmm as mm
    from openmm import app,unit
    import parmed
    sys.path.insert(0,str(RESEARCH))
    from rigid_water_constraints import ensure_rigid_water
    top=app.AmberPrmtopFile(str(args.topology));restart=app.AmberInpcrdFile(str(args.coordinates))
    xyz=np.asarray(restart.positions.value_in_unit(unit.nanometer))
    vectors=np.asarray(restart.boxVectors.value_in_unit(unit.nanometer))
    box=np.diag(vectors)
    if not np.allclose(vectors,np.diag(box),rtol=0,atol=1e-10) or min(box)<=2:raise ValueError('unsupported membrane cell')
    expected=32512 if args.kind=='popc' else 30976
    if len(xyz)!=expected:raise ValueError('unexpected membrane atom count')
    bonds=[(a.index,b.index) for a,b in top.topology.bonds()]
    xyz,owners=geometry.whole_molecules(xyz,box,bonds)
    system=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=protocol['cutoff_nm']*unit.nanometer,
        constraints=app.HBonds,rigidWater=True,ewaldErrorTolerance=protocol['ewald_accuracy'],removeCMMotion=False)
    water,_=ensure_rigid_water(system,top.topology)
    expected_constraints=25856 if args.kind=='popc' else 24867
    if system.getNumConstraints()!=expected_constraints:raise ValueError('corrected membrane constraint count differs')
    nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
    nb.setUseDispersionCorrection(protocol['dispersion_correction'])
    nb.setUseSwitchingFunction(False);nb.setExceptionsUsePeriodicBoundaryConditions(True)
    if args.coarse_minimizer:
        followup=phase2.load_json(PROTOCOL.with_name('membrane-minimizer-resource-followup-v1.json').read_text())
        nb.setPMEParameters(followup['minimizer_alpha_per_nm']/unit.nanometer,*followup['minimizer_grid'])
    masses=np.array([system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(expected)])
    if not np.isfinite(masses).all() or min(masses)<=0:raise ValueError('invalid masses')
    pairs,targets=geometry.constraint_arrays(system)
    restraint=mm.CustomExternalForce('0.5*prep_k*periodicdistance(x,y,z,x0,y0,z0)^2')
    restraint.addGlobalParameter('prep_k',0.)
    for name in ('x0','y0','z0'):restraint.addPerParticleParameter(name)
    if args.kind=='walp':
        for i in range(373):
            if masses[i]>2.1:restraint.addParticle(i,xyz[i].tolist())
    system.addForce(restraint)
    integ=mm.VerletIntegrator(.001*unit.picosecond)
    integ.setConstraintTolerance(protocol.get('optimizer_constraint_tolerance',1e-9))
    residues=[np.array([a.index for a in residue.atoms()],dtype=int) for residue in top.topology.residues()]
    # Keep coordinate checkpoints independent of a second full ParmEd topology.
    # Release the Python Amber reader before OpenMM allocates its PME workspace.
    del top,restart,nb
    gc.collect()
    ctx=mm.Context(system,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':str(protocol['threads'])})
    ctx.setPositions(xyz*unit.nanometer);ctx.applyConstraints(1e-9)
    original_lj=None
    if protocol.get('continuous_optimizer',False):
        state=ctx.getState(getPositions=True,getForces=True)
        xyz=np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        original_forces=np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        del ctx,integ;gc.collect()
        nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
        original_lj=[nb.getParticleParameters(i) for i in range(expected)]
        lj=mm.CustomNonbondedForce('4*sqrt(epsilon1*epsilon2)*(s^12-s^6-sc^12+sc^6);s=0.5*(sigma1+sigma2)/r;sc=0.5*(sigma1+sigma2)/rc')
        lj.addGlobalParameter('rc',protocol['cutoff_nm']);lj.addPerParticleParameter('sigma');lj.addPerParticleParameter('epsilon')
        lj.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic);lj.setCutoffDistance(protocol['cutoff_nm']*unit.nanometer)
        lj.setUseLongRangeCorrection(False)
        for i,(charge,sigma,epsilon) in enumerate(original_lj):
            lj.addParticle([sigma,epsilon]);nb.setParticleParameters(i,charge,sigma,0*unit.kilojoule_per_mole)
        for i in range(nb.getNumExceptions()):
            a,b,*_=nb.getExceptionParameters(i);lj.addExclusion(a,b)
        nb.setUseDispersionCorrection(False);optimizer_force=system.addForce(lj)
        integ=mm.VerletIntegrator(.001*unit.picosecond);integ.setConstraintTolerance(protocol['optimizer_constraint_tolerance'])
        ctx=mm.Context(system,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':str(protocol['threads'])})
        ctx.setPositions(xyz*unit.nanometer)
        forces=np.asarray(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        difference=np.abs(forces-original_forces)
        failures=int(np.sum(difference>.01+1e-4*np.abs(original_forces)))
        phase2.write_json(args.output/'optimizer-force-preflight.json',{'passed':failures==0,'force_components_over_limit':failures,
            'maximum_force_error_kj_mol_nm':float(np.max(difference)),
            'optimizer_energy':'LJ energy shifted; fixed-cell original dispersion constant omitted; exceptions unchanged'})
        if failures or not np.isfinite(forces).all():raise ValueError('optimizer-only LJ force preservation failed')
    schedule=protocol['popc_restraint_k_kj_mol_nm2'] if args.kind=='popc' else protocol['walp_restraint_k_kj_mol_nm2']
    stages=[]
    for index,(iterations,k) in enumerate(zip(protocol['minimization_iteration_schedule'],schedule),1):
        ctx.setParameter('prep_k',k)
        before=ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if index==1:
            mesh={'ewald_accuracy':protocol['ewald_accuracy'],'threads':protocol['threads']}
            try:
                pme=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce)).getPMEParametersInContext(ctx)
                alpha=pme[0]
                mesh.update(alpha_per_nm=float(alpha.value_in_unit(unit.nanometer**-1) if hasattr(alpha,'value_in_unit') else alpha),grid=list(pme[1:]))
            except mm.OpenMMException as error:
                # Some CPU plugins expose no reciprocal-kernel query. The energy
                # evaluation above must still succeed; this diagnostic is optional.
                mesh['query_unavailable']=str(error)
            phase2.write_json(args.output/'mesh.json',mesh)
        start=time.monotonic()
        mm.LocalEnergyMinimizer.minimize(ctx,protocol['minimization_tolerance_kj_mol_nm'],iterations)
        if 'coordinate_projection_tolerance' in protocol:
            ctx.applyConstraints(protocol['coordinate_projection_tolerance'])
        state=ctx.getState(getEnergy=True,getPositions=True,getForces=True)
        after=state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        q=np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        forces=np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        if not np.isfinite(before) or not np.isfinite(after) or after>before+1e-5:raise ValueError('invalid or increasing minimization energy')
        tangent=geometry.tangent_forces(q,forces,box,pairs)
        error=geometry.constraint_error(q,box,pairs,targets)
        contact=geometry.heavy_contact_lower_bound(q,box,owners,masses)
        residue_rms=max(float(np.sqrt(np.mean(tangent[ids]**2))) for ids in residues)
        rms=float(np.sqrt(np.mean(tangent**2)));maximum=float(np.max(np.linalg.norm(tangent,axis=1)))
        passed=(k==0 and error<=1e-4 and contact['distance_nm']>=.2 and rms<=10 and maximum<=100 and residue_rms<=25)
        record={'stage':index,'max_iterations':iterations,'restraint_k':k,'seconds':time.monotonic()-start,
            'energy_before_kj_mol':before,'energy_after_kj_mol':after,'constraint_error':error,
            'tangent_component_rms_kj_mol_nm':rms,'tangent_atom_maximum_kj_mol_nm':maximum,
            'maximum_per_residue_tangent_rms':residue_rms,'raw_atom_force_maximum':float(np.max(np.linalg.norm(forces,axis=1))),
            'contact':contact,'minimization_screens_passed':passed}
        if original_lj is not None:record['energy_convention']='Optimizer-only shifted LJ, no dispersion constant; original model restored for final screening'
        np.savez_compressed(args.output/f'stage-{index}-forces.npz',forces_kj_mol_nm=forces)
        if error>1e-4:raise ValueError('in-memory rigid geometry failed')
        coordinate=args.output/f'stage-{index}.inpcrd'
        restart_out=parmed.amber.Rst7(natom=expected,title='bounded constrained membrane preparation')
        restart_out.coordinates=q*10;restart_out.box=np.concatenate([box*10,[90.,90.,90.]])
        restart_out.write(str(coordinate))
        saved=np.asarray(app.AmberInpcrdFile(str(coordinate)).positions.value_in_unit(unit.nanometer))
        record['serialized_constraint_error']=geometry.constraint_error(saved,box,pairs,targets)
        record['coordinate_sha256']=phase2.sha(coordinate)
        if record['serialized_constraint_error']>1e-4:raise ValueError('serialized rigid geometry failed')
        stages.append(record);phase2.write_json(args.output/f'stage-{index}.json',record)
        if passed:
            if args.coarse_minimizer:
                del ctx,integ
                gc.collect()
                if original_lj is not None:
                    nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
                    for i,parameters in enumerate(original_lj):nb.setParticleParameters(i,*parameters)
                    nb.setUseDispersionCorrection(protocol['dispersion_correction'])
                    system.removeForce(optimizer_force)
                nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
                nb.setPMEParameters(followup['final_screen_alpha_per_nm']/unit.nanometer,*followup['final_screen_grid'])
                integ=mm.VerletIntegrator(.001*unit.picosecond)
                ctx=mm.Context(system,integ,mm.Platform.getPlatformByName('CPU'),{'Threads':str(protocol['threads'])})
                # Screen the actual serialized checkpoint, including rounding.
                ctx.setPositions(saved*unit.nanometer)
                state=ctx.getState(getEnergy=True,getForces=True)
                forces=np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
                tangent=geometry.tangent_forces(saved,forces,box,pairs)
                fine_rms=float(np.sqrt(np.mean(tangent**2)));fine_max=float(np.max(np.linalg.norm(tangent,axis=1)))
                fine_residue=max(float(np.sqrt(np.mean(tangent[ids]**2))) for ids in residues)
                fine_energy=state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                fine_passed=bool(np.isfinite(fine_energy) and fine_rms<=10 and fine_max<=100 and fine_residue<=25)
                record['fine_grid_screen']={'grid':followup['final_screen_grid'],'energy_kj_mol':fine_energy,
                    'tangent_component_rms_kj_mol_nm':fine_rms,'tangent_atom_maximum_kj_mol_nm':fine_max,
                    'maximum_per_residue_tangent_rms':fine_residue,'passed':fine_passed,
                    'geometry':'serialized candidate coordinates','energy_convention':'original unshifted LJ and dispersion correction'}
                phase2.write_json(args.output/'fine-grid-screen.json',record['fine_grid_screen'])
                np.savez_compressed(args.output/'fine-grid-forces.npz',forces_kj_mol_nm=forces)
                if not fine_passed:
                    return {'status':'minimization_unresolved','stages':stages,'water_constraints':water,
                        'constraints':len(pairs),'atoms':expected,'limitation':'Coarse minimizer passed; finer-grid tangent-force screen failed. No prepared checkpoint accepted.'}
            # The restraint default and final context value are both zero.
            with (args.output/'system.xml').open('x') as stream:stream.write(mm.XmlSerializer.serialize(system))
            return {'status':'constrained_minimization_screens_passed','stages':stages,'water_constraints':water,
                'constraints':len(pairs),'atoms':expected,'candidate_coordinates':coordinate.name,
                'candidate_coordinates_sha256':phase2.sha(coordinate),
                'limitation':'Not heated, equilibrated, independently force-validated or accepted for a physical membrane benchmark'}
    return {'status':'minimization_unresolved','stages':stages,'water_constraints':water,'constraints':len(pairs),
        'atoms':expected,'limitation':'Bounded stages completed; final tangent-force or contact screens remain open. Checkpoints retain geometry evidence only.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=['assemble','minimize']);parser.add_argument('--kind',choices=['popc','walp'],default='walp')
    for name in ('topology','coordinates','output'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--worker',action='store_true')
    parser.add_argument('--resource-followup',action='store_true')
    parser.add_argument('--coarse-minimizer',action='store_true')
    args=parser.parse_args()
    for name in ('topology','coordinates','output'):setattr(args,name,getattr(args,name).resolve())
    protocol=phase2.load_json(PROTOCOL.read_text())
    if args.resource_followup:
        followup=phase2.load_json(PROTOCOL.with_name('membrane-pme-resource-followup-v1.json').read_text())
        protocol['ewald_accuracy']=followup['preparation_ewald_accuracy']
    if args.coarse_minimizer and not args.resource_followup:raise ValueError('coarse minimizer requires the explicit preparation PME follow-up')
    if args.worker:
        resource.setrlimit(resource.RLIMIT_AS,(protocol['address_space_limit_bytes'],)*2)
        result=assembly(args) if args.command=='assemble' else minimize(args,protocol)
        print(json.dumps(result,allow_nan=False));return 0
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'kind':args.kind,'command':args.command}
    try:
        phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
        if args.command=='assemble' or args.kind=='popc':
            if phase2.sha(args.topology)!=protocol['popc_topology_sha256'] or phase2.sha(args.coordinates)!=protocol['popc_coordinates_sha256']:
                raise ValueError('full POPC source identity differs')
        else:
            assembly_manifest=phase2.load_json((args.topology.parent/'manifest.json').read_text())
            if assembly_manifest.get('status')!='assembly_audit_passed' or any(
                assembly_manifest['output_sha256'].get(p.name)!=phase2.sha(p) for p in (args.topology,args.coordinates)):
                raise ValueError('WALP inputs do not match a passed assembly audit')
        if phase2.sha(SCAFFOLD)!=protocol['walp_scaffold_sha256']:raise ValueError('WALP scaffold identity differs')
        files=[Path(__file__).resolve(),Path(geometry.__file__).resolve(),Path(phase2.__file__).resolve(),PROTOCOL,
            args.topology,args.coordinates,SCAFFOLD,RESEARCH/'assemble_walp23_popc.py',RESEARCH/'rigid_water_constraints.py']
        if args.command=='minimize':files.append(PROTOCOL.with_name('membrane-memory-followup-v1.json'))
        if args.resource_followup:files.append(PROTOCOL.with_name('membrane-pme-resource-followup-v1.json'))
        if args.coarse_minimizer:files.append(PROTOCOL.with_name('membrane-minimizer-resource-followup-v1.json'))
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        command=[sys.executable,str(Path(__file__).resolve()),args.command,'--kind',args.kind,'--topology',str(args.topology),'--coordinates',str(args.coordinates),'--output',str(args.output),'--worker']
        if args.resource_followup:command.append('--resource-followup')
        if args.coarse_minimizer:command.append('--coarse-minimizer')
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        timeout=protocol['assembly_wall_limit_seconds'] if args.command=='assemble' else protocol['minimization_wall_limit_seconds']
        start=time.monotonic()
        timed_out=False
        with (args.output/'worker.stdout').open('x') as out,(args.output/'worker.stderr').open('x') as err:
            child=subprocess.Popen(command,stdout=out,stderr=err,env=env)
            while True:
                pid,status,usage=os.wait4(child.pid,os.WNOHANG)
                if pid:break
                if time.monotonic()-start>=timeout:
                    timed_out=True
                    child.kill();_,status,usage=os.wait4(child.pid,0);break
                time.sleep(.1)
        child.returncode=os.waitstatus_to_exitcode(status)
        report.update(wall_seconds=time.monotonic()-start,peak_rss_kib=usage.ru_maxrss,exit_code=child.returncode,timed_out=timed_out)
        if child.returncode:raise ValueError('bounded membrane worker failed; see retained stderr and stage records')
        report['measurements']=phase2.load_json((args.output/'worker.stdout').read_text())
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('source changed during preparation')
        report['output_sha256']={p.name:phase2.sha(p) for p in args.output.iterdir() if p.is_file()}
        report['status']='assembly_audit_passed' if args.command=='assemble' else report['measurements']['status']
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ('status','failure','wall_seconds','peak_rss_kib')},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
