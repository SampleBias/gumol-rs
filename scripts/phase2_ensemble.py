#!/usr/bin/env python3
"""Bounded multi-seed water investigations with an independent ensemble engine."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import shutil
import sys
import time

import phase2
from phase2_molecular_npt import capture_process

ROOT = phase2.ROOT
PROTOCOL = ROOT / 'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/longer-ensemble-protocol-v1.json'


def reference_system(fixture, platform, constrained=False, pme_settings=None):
    import openmm as mm
    from openmm import app, unit
    pdb = app.PDBFile(str(fixture / 'tip3p.pdb'))
    system = app.ForceField('amber14/tip3p.xml').createSystem(
        pdb.topology, nonbondedMethod=app.PME if platform == 'CPU' else app.Ewald,
        nonbondedCutoff=.7 * unit.nanometer, ewaldErrorTolerance=1e-9 if platform == 'CPU' else 1e-10,
        rigidWater=constrained, removeCMMotion=False, **({'flexibleConstraints':True} if constrained else {}))
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    if platform == 'CPU' and pme_settings is not None:
        nb.setPMEParameters(pme_settings['reference_pme_alpha_per_nm']/unit.nanometer,
                            *pme_settings['reference_pme_grid'])
    nb.setUseDispersionCorrection(False)
    nb.setUseSwitchingFunction(False)
    lj = mm.CustomNonbondedForce('4*sqrt(epsilon1*epsilon2)*(s^12-s^6-sc^12+sc^6); s=0.5*(sigma1+sigma2)/r; sc=0.5*(sigma1+sigma2)/rc')
    lj.addGlobalParameter('rc', .7)
    lj.addPerParticleParameter('sigma')
    lj.addPerParticleParameter('epsilon')
    lj.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    lj.setCutoffDistance(.7 * unit.nanometer)
    lj.setUseLongRangeCorrection(False)
    for i in range(system.getNumParticles()):
        q, sigma, eps = nb.getParticleParameters(i)
        lj.addParticle([sigma, eps])
        nb.setParticleParameters(i, q, sigma, 0 * unit.kilojoule_per_mole)
    for i in range(nb.getNumExceptions()):
        a, b, q, _, eps = nb.getExceptionParameters(i)
        if q.value_in_unit(unit.elementary_charge**2) != 0 or eps.value_in_unit(unit.kilojoule_per_mole) != 0:
            raise ValueError('this independent water reference cannot represent active exceptions')
        lj.addExclusion(a, b)
    system.addForce(lj)
    if system.getNumParticles() != 342 or nb.getNumExceptions() != 342 or (constrained and system.getNumConstraints() != 342):
        raise ValueError('reference water identity differs')
    return system


def evaluate(context, q, box):
    import numpy as np
    import openmm as mm
    from openmm import unit
    context.setPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
    context.setPositions(q*unit.nanometer)
    state = context.getState(getEnergy=True, getForces=True)
    return (state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
            np.asarray(state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer)))


def numerical_checks(fixture, frames, compare_cpu=False, pme_settings=None):
    import numpy as np
    import openmm as mm
    from openmm import unit
    integrator = mm.VerletIntegrator(.001*unit.picoseconds)
    context = mm.Context(reference_system(fixture, 'Reference'), integrator, mm.Platform.getPlatformByName('Reference'))
    if compare_cpu:
        cpu_integrator = mm.VerletIntegrator(.001*unit.picoseconds)
        cpu = mm.Context(reference_system(fixture, 'CPU', pme_settings=pme_settings), cpu_integrator,
                         mm.Platform.getPlatformByName('CPU'), {'Threads':'1'})
    checks, energy0, actual0, cpu0 = [], None, None, None
    for frame in frames:
        q, force, box = (np.asarray(frame[k], dtype=float) for k in ('positions_nm','forces_kj_mol_nm','box_nm'))
        if q.shape != (342,3) or force.shape != (342,3) or box.shape != (3,) or not all(np.isfinite(x).all() for x in (q, force, box)):
            raise ValueError('invalid checkpoint shape or values')
        energy, expected = evaluate(context, q, box)
        actual = float(frame['energy_kj_mol'])
        if energy0 is None: energy0, actual0 = energy, actual
        difference = np.abs(force-expected)
        check = {'force_failures':int(np.sum(difference > .01+1e-4*np.abs(expected))),
                 'maximum_force_error':float(np.max(difference)),
                 'energy_change_error':abs((actual-actual0)-(energy-energy0)),
                 'energy_change_limit':.01+1e-5*abs(energy-energy0)}
        if compare_cpu:
            ce, cf = evaluate(cpu, q, box)
            if cpu0 is None: cpu0 = ce
            check.update(cpu_force_failures=int(np.sum(np.abs(cf-expected) > .01+1e-4*np.abs(expected))),
                         cpu_maximum_force_error=float(np.max(np.abs(cf-expected))),
                         cpu_energy_change_error=abs((ce-cpu0)-(energy-energy0)))
        check['passed'] = (check['force_failures'] == 0 and check['energy_change_error'] <= check['energy_change_limit']
                           and (not compare_cpu or (check['cpu_force_failures'] == 0 and check['cpu_energy_change_error'] <= check['energy_change_limit'])))
        checks.append(check)
    return {'passed':all(x['passed'] for x in checks), 'checks':checks}


def settings(protocol, dt, seeds, gpu):
    return {'timestep_fs':float(dt), 'warmup_steps':int(protocol['warmup_ps']*1000/dt),
            'sample_steps':int(protocol['analyzed_ps']*1000/dt),
            'sample_interval':int(protocol['sample_interval_ps']*1000/dt),
            'trial_interval':protocol['trial_interval_steps'], 'volume_change_angstrom3':protocol['volume_change_angstrom3'],
            'temperature_k':protocol['temperature_k'], 'csvr_relaxation_fs':protocol['csvr_relaxation_fs'],
            'velocity_seed':seeds[0], 'thermostat_seed':seeds[1], 'barostat_seed':seeds[2],
            'pme_spacing_angstrom':protocol['pme_spacing_angstrom'], 'lj_energy_shift':True, 'gpu':gpu}


def reference_run(fixture, config, output, pme_settings=None):
    import numpy as np
    import openmm as mm
    from openmm import app, unit
    system = reference_system(fixture, 'CPU', constrained=True, pme_settings=pme_settings)
    barostat = mm.MonteCarloBarostat(1*unit.bar, config['temperature_k']*unit.kelvin, config['trial_interval'])
    barostat.setRandomNumberSeed(config['barostat_seed'])
    system.addForce(barostat)
    integ = mm.LangevinMiddleIntegrator(config['temperature_k']*unit.kelvin, 10/unit.picosecond,
                                       config['timestep_fs']*.001*unit.picoseconds)
    integ.setConstraintTolerance(1e-9)
    integ.setRandomNumberSeed(config['thermostat_seed'])
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName('CPU'), {'Threads':'1'})
    restart = app.AmberInpcrdFile(str(fixture/'tip3p.inpcrd'))
    ctx.setPositions(restart.positions)
    ctx.applyConstraints(1e-9)
    ctx.setVelocitiesToTemperature(config['temperature_k']*unit.kelvin, config['velocity_seed'])
    ctx.applyVelocityConstraints(1e-9)
    integ.step(config['warmup_steps'])
    samples, maximum, checkpoints = 0, 0., []
    with (output/'reference-samples.jsonl').open('x') as stream:
        for j in range(config['sample_steps']//config['sample_interval']):
            integ.step(config['sample_interval'])
            state = ctx.getState(getEnergy=True, getPositions=True)
            k = state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
            row = {'step':config['warmup_steps']+(j+1)*config['sample_interval'],
                   'kinetic_kj_mol':k, 'temperature_k':2*k/(684*.00831446261815324),
                   'potential_kj_mol':state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole),
                   'volume_nm3':state.getPeriodicBoxVolume().value_in_unit(unit.nanometer**3)}
            stream.write(json.dumps(row, allow_nan=False)+'\n')
            q = np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
            box = np.diag(state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
            # Independent sampled check; Gumol alone has a persisted every-step audit.
            for site1,site2,d in ((0,1,.09572),(0,2,.09572),(1,2,.15139006545273224)):
                delta = q.reshape(114,3,3)[:,site1]-q.reshape(114,3,3)[:,site2]
                delta -= box*np.rint(delta/box)
                maximum = max(maximum,float(np.max(np.abs(np.linalg.norm(delta,axis=1)/d-1))))
            if (j+1) % max(1,(config['sample_steps']//config['sample_interval'])//5) == 0:
                force=np.asarray(ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
                checkpoints.append({'step':row['step'],'positions_nm':q.tolist(),'box_nm':box.tolist(),
                    'forces_kj_mol_nm':force.tolist(),'energy_kj_mol':row['potential_kj_mol']})
            samples += 1
    phase2.write_json(output/'reference-checkpoints.json',checkpoints)
    return {'samples':samples,'sampled_geometry_error':maximum,'platform':'CPU','integrator':'LangevinMiddle',
            'precision':'OpenMM CPU implementation; independent Reference checkpoint screens are recorded separately'}


def describe(values):
    import numpy as np
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or len(x) < 20 or not np.isfinite(x).all(): raise ValueError('invalid observable series')
    z=x-np.mean(x)
    variance=float(np.var(x,ddof=1))
    if variance <= 0: raise ValueError('constant observable cannot establish sampling')
    corr=np.fft.irfft(abs(np.fft.rfft(z,n=2*len(z)))**2)[:len(z)]/np.arange(len(z),0,-1)
    corr /= corr[0]
    positive, previous = 0., math.inf
    for i in range(1,len(corr)-1,2):
        pair=float(corr[i]+corr[i+1])
        if pair <= 0: break
        pair=min(pair,previous); previous=pair; positive+=pair
    ess=float(len(x)/max(1.,1+2*positive))
    first,last=x[:len(x)//2],x[len(x)//2:]
    return {'mean':float(np.mean(x)),'variance':variance,'effective_samples':ess,
            'first_half_mean':float(np.mean(first)),'last_half_mean':float(np.mean(last)),
            'half_difference':float(np.mean(last)-np.mean(first)),
            'half_difference_standard_error':math.sqrt(4*variance/ess)}


def analyze_case(path, config):
    import numpy as np
    summary={}
    for name,file in [('gumol','samples.jsonl'),('reference','reference-samples.jsonl')]:
        rows=[phase2.load_json(line) for line in (path/file).read_text().splitlines()]
        if len(rows) != config['sample_steps']//config['sample_interval']: raise ValueError('missing samples')
        if any(r['step'] != config['warmup_steps']+(i+1)*config['sample_interval'] for i,r in enumerate(rows)): raise ValueError('sample order differs')
        summary[name]={key:describe([r[key] for r in rows]) for key in ('temperature_k','potential_kj_mol','volume_nm3','kinetic_kj_mol')}
        expected=342*.00831446261815324*config['temperature_k']
        summary[name]['kinetic_moment_ratios']={'mean':summary[name]['kinetic_kj_mol']['mean']/expected,
            'variance':summary[name]['kinetic_kj_mol']['variance']/(342*(.00831446261815324*config['temperature_k'])**2)}
    return summary


def compare_replicas(cases):
    import numpy as np
    result={}
    for dt in (1,2):
        selected=[c for c in cases if c['timestep_fs']==dt and c.get('status')=='completed']
        if len(selected)!=3:
            result[str(dt)]={'status':'incomplete'}; continue
        metrics={}
        for metric in ('temperature_k','potential_kj_mol','volume_nm3'):
            a=np.array([c['statistics']['gumol'][metric]['mean'] for c in selected])
            b=np.array([c['statistics']['reference'][metric]['mean'] for c in selected])
            delta=float(np.mean(a)-np.mean(b))
            half=4.302652729911275*math.sqrt(float(np.var(a,ddof=1)/3+np.var(b,ddof=1)/3))
            margin=5. if metric=='temperature_k' else .5*114 if metric=='potential_kj_mol' else .02*float(np.mean(b))
            enough=all(c['statistics'][engine][metric]['effective_samples']>=20 for c in selected for engine in ('gumol','reference'))
            stationarity=all(abs(c['statistics'][engine][metric]['half_difference']) <= 1.96*c['statistics'][engine][metric]['half_difference_standard_error'] for c in selected for engine in ('gumol','reference'))
            status='within_engineering_margin' if enough and stationarity and abs(delta)+half<margin else 'unresolved'
            metrics[metric]={'status':status,'difference':delta,'interval':[delta-half,delta+half], 'margin':margin,'ess_met':enough,'stationarity_screen_met':stationarity}
        result[str(dt)]={'status':'engineering_screen_passed' if all(m['status']=='within_engineering_margin' for m in metrics.values()) else 'unresolved','metrics':metrics}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path); parser.add_argument('--gpu',action='store_true')
    parser.add_argument('--preflight',action='store_true');parser.add_argument('--preflight-report',type=Path)
    parser.add_argument('--reference-worker',action='store_true');parser.add_argument('--case-settings',type=Path)
    parser.add_argument('--reference-resource-followup',action='store_true')
    parser.add_argument('--reference-settings',type=Path)
    parser.add_argument('--reuse-native-attempt',type=Path)
    args=parser.parse_args();args.fixture=args.fixture.resolve();args.output=args.output.resolve()
    protocol=phase2.load_json(PROTOCOL.read_text())
    followup_path=args.reference_settings.resolve() if args.reference_settings is not None else PROTOCOL.with_name('ensemble-reference-resource-followup-v1.json')
    followup=phase2.load_json(followup_path.read_text()) if args.reference_resource_followup or args.reference_settings is not None else None
    if args.reference_worker:
        config=phase2.load_json(args.case_settings.read_text())
        print(json.dumps(reference_run(args.fixture,config,args.output,followup),allow_nan=False));return 0
    args.output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','failure':None,'cases':[]}
    try:
        report['reference_versions']=phase2.versions(phase2.load_json(phase2.PROFILE.read_text()))
        if args.binary is None: raise ValueError('binary required')
        args.binary=args.binary.resolve()
        if phase2.sha(args.fixture/'manifest.json')!=protocol['fixture_manifest_sha256']:raise ValueError('fixture identity differs')
        fixture=phase2.load_json((args.fixture/'manifest.json').read_text())
        for n,h in fixture['output_sha256'].items():
            if phase2.sha(args.fixture/n)!=h: raise ValueError('fixture bytes changed')
        files=[Path(__file__).resolve(),Path(phase2.__file__).resolve(),PROTOCOL,args.binary,ROOT/'examples/phase2_ensemble.rs',ROOT/'gumol-input/src/amber.rs',ROOT/'gumol-sim/src/md/monte_carlo_barostat.rs',ROOT/'gumol-sim/src/md/molecular_dynamics.rs']
        if followup is not None:files.append(followup_path)
        pins=phase2.snapshot_sources(files,args.output);report['input_sha256']=pins
        env=dict(os.environ,RAYON_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        if args.preflight:
            import numpy as np
            import parmed
            source=phase2.load_json((ROOT/'dev_archive/generated/phase2-build/nve-attempt-1/2fs.json').read_text())
            frames=[]
            config=settings(protocol,1,protocol['seed_triplets'][0],False)
            for index in (0,125,250,375,500):
                path=args.output/f'static-{index}';path.mkdir()
                coordinates=path/'frame.inpcrd'
                structure=parmed.load_file(str(args.fixture/'tip3p.prmtop'))
                structure.coordinates=np.asarray(source['frames'][index]['positions_nm'])*10
                structure.box=[15.5]*3+[90.]*3; structure.save(str(coordinates))
                phase2.write_json(path/'settings.json',config)
                command=[str(args.binary),str(args.fixture/'tip3p.prmtop'),str(coordinates),str(path/'settings.json'),str(path),'--static']
                child=subprocess.run(command,env=env,capture_output=True,text=True,timeout=60)
                if child.returncode:raise ValueError(child.stderr)
                frames.append(phase2.load_json((path/'capture.json').read_text()))
            report['numerical_preflight']=numerical_checks(args.fixture,frames,True,followup)
            if not report['numerical_preflight']['passed']: raise ValueError('shifted LJ / mesh / independent CPU preflight failed')
        else:
            if args.preflight_report is None: raise ValueError('passing preflight report is required')
            preflight=phase2.load_json(args.preflight_report.read_text())
            if preflight.get('status')!='passed' or preflight['input_sha256'][str(PROTOCOL)]!=phase2.sha(PROTOCOL):raise ValueError('preflight failed or protocol changed')
            if followup is not None and preflight['input_sha256'].get(str(followup_path))!=phase2.sha(followup_path):raise ValueError('explicit reference PME follow-up needs its own passing preflight')
            for dt in protocol['timestep_fs']:
                for replica,seeds in enumerate(protocol['seed_triplets'],1):
                    case={'timestep_fs':dt,'replica':replica,'status':'failed'};report['cases'].append(case)
                    directory=args.output/f'{dt}fs-{replica}'; directory.mkdir()
                    config=settings(protocol,dt,seeds,args.gpu);phase2.write_json(directory/'settings.json',config)
                    command=[str(args.binary),str(args.fixture/'tip3p.prmtop'),str(args.fixture/'tip3p.inpcrd'),str(directory/'settings.json'),str(directory)]
                    start=time.monotonic()
                    prior=args.reuse_native_attempt.resolve() if args.reuse_native_attempt is not None else None
                    if prior is not None and (prior/directory.name/'capture.json').is_file():
                        previous=phase2.load_json((prior/'manifest.json').read_text())
                        native_files=[args.binary,ROOT/'examples/phase2_ensemble.rs',ROOT/'gumol-input/src/amber.rs',ROOT/'gumol-sim/src/md/monte_carlo_barostat.rs',ROOT/'gumol-sim/src/md/molecular_dynamics.rs']
                        if any(previous['input_sha256'].get(str(p))!=phase2.sha(p) for p in native_files):raise ValueError('native reuse source or executable differs')
                        if phase2.load_json((prior/directory.name/'settings.json').read_text())!=config:raise ValueError('native reuse settings differ')
                        for name in ('capture.json','constraints.jsonl','samples.jsonl','capture.stdout','capture.stderr'):
                            source=prior/directory.name/name;shutil.copy2(source,directory/name)
                            if phase2.sha(source)!=phase2.sha(directory/name):raise ValueError('native reuse bytes differ')
                        old=next(c for c in previous['cases'] if c['timestep_fs']==dt and c['replica']==replica)
                        if phase2.sha(directory/'constraints.jsonl')!=old['geometry_history']['sha256']:raise ValueError('prior geometry bytes changed')
                        case['reused_native_capture']={'attempt':str(prior),'manifest_sha256':phase2.sha(prior/'manifest.json'),'original_capture_seconds':old['capture_seconds']}
                        code,rss=0,old['peak_rss_kib']
                    else:
                        with (directory/'capture.stdout').open('x') as out,(directory/'capture.stderr').open('x') as err:
                            code,rss=capture_process(command,out,err,env,protocol['capture_wall_limit_seconds'],args.gpu)
                    case.update(capture_seconds=time.monotonic()-start,peak_rss_kib=rss)
                    if code:raise ValueError(f'native capture failed for {dt}fs-{replica}: {code}')
                    capture=phase2.load_json((directory/'capture.json').read_text())
                    total=config['warmup_steps']+config['sample_steps']
                    if capture['completed_steps']!=total:raise ValueError('incomplete capture')
                    case['geometry_history']=phase2.verify_history(directory/'constraints.jsonl',total)
                    if args.gpu:
                        expected=1+total+capture['accepted_trials']+capture['checkpoint_count']
                        if capture['device']['pair']!=[expected,0,0] or capture['device']['coulomb']!=[expected,0,0]: raise ValueError('required-device counters differ')
                        case['device']=capture['device']
                    case['checkpoints']=numerical_checks(args.fixture,capture['checkpoints'])
                    if not case['checkpoints']['passed']:raise ValueError('independent checkpoint comparison failed')
                    start=time.monotonic()
                    reference_command=[sys.executable,str(Path(__file__).resolve()),'--fixture',str(args.fixture),'--output',str(directory),'--reference-worker','--case-settings',str(directory/'settings.json')]
                    if followup is not None:reference_command.append('--reference-resource-followup')
                    if args.reference_settings is not None:reference_command.extend(['--reference-settings',str(followup_path)])
                    with (directory/'reference.stdout').open('x') as out,(directory/'reference.stderr').open('x') as err:
                        code,rss=capture_process(reference_command,out,err,env,protocol['reference_wall_limit_seconds'],False)
                    case.update(reference_seconds=time.monotonic()-start,reference_peak_rss_kib=rss)
                    if code:raise ValueError(f'independent dynamics worker failed for {directory.name}: {code}; see retained stderr')
                    case['reference']=phase2.load_json((directory/'reference.stdout').read_text())
                    if case['reference']['sampled_geometry_error']>1e-4:raise ValueError('reference geometry failed')
                    case['statistics']=analyze_case(directory,config);case['status']='completed'
                    case['output_sha256']={p.name:phase2.sha(p) for p in directory.iterdir() if p.is_file()}
                    phase2.write_json(directory/'result.json',case)
                    print(json.dumps({'case':f'{dt}fs-{replica}','status':'completed','seconds':case['capture_seconds']}),flush=True)
            report['ensemble_assessment']=compare_replicas(report['cases'])
        if any(phase2.sha(p)!=pins[str(p)] for p in files):raise ValueError('source changed during validation')
        report['status']='passed' if args.preflight else 'completed_engineering_investigation'
    except Exception as error:report['failure']=str(error)
    phase2.write_json(args.output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ('status','failure','ensemble_assessment')},allow_nan=False))
    return int(report['status']=='failed')


if __name__=='__main__':raise SystemExit(main())
