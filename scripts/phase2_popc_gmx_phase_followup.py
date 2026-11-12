#!/usr/bin/env python3
"""Retained one-case diagnostic of GROMACS velocity-Verlet startup phase."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import (
    AMBER_TOPOLOGY, DATA, GMX, HISTORY, LIBRARY, MDP, PROTOCOL as BASE_PROTOCOL,
    SOURCE_TOPOLOGY, comparison, read_series, run, write_g96,
)
from phase2_membrane_reference import source_system

ROOT=phase2.ROOT
GATE=ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL=GATE/'published-popc-gromacs-phase-followup-v1.json'
ORIGINAL=DATA/'short-dynamics-recovery-v1/100000'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--protocol',type=Path,default=PROTOCOL)
    parser.add_argument('--original',type=Path,default=ORIGINAL)
    args=parser.parse_args()
    output=args.output.resolve()
    protocol_path=args.protocol.resolve()
    original=args.original.resolve()
    protocol=phase2.load_json(protocol_path.read_text())
    baseline=phase2.load_json(BASE_PROTOCOL.read_text())
    first_followup=DATA/'short-dynamics-phase-followup-v1/manifest.json'
    if 'first_followup_manifest_sha256' in protocol:
        if (phase2.sha(first_followup)!=protocol['first_followup_manifest_sha256']
                or phase2.load_json(first_followup.read_text())['status']!='phase_followup_screens_passed'):
            raise ValueError('first phase follow-up differs or did not pass')
    for path,key in ((BASE_PROTOCOL,'original_protocol_sha256'),
                     (original/'result.json','original_case_sha256'),
                     (original/'native/state-0.json','original_native_state0_sha256'),
                     (original/'gromacs/velocities.xvg','original_gromacs_velocities_sha256')):
        if phase2.sha(path)!=protocol[key]:
            raise ValueError(f'follow-up input differs: {path}')
    original_case=phase2.load_json((original/'result.json').read_text())
    if original_case['passed'] or original_case['time_ps']!=protocol['case_time_ps']:
        raise ValueError('original case outcome differs')
    output.mkdir(parents=True,exist_ok=False)
    report={'schema_version':1,'status':'failed','scope':protocol['scope']}
    try:
        import openmm as mm
        from openmm import unit
        from openmm import app
        files=[Path(__file__).resolve(),ROOT/'scripts/phase2.py',
               ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
               ROOT/'scripts/phase2_membrane_reference.py',protocol_path,BASE_PROTOCOL,
               SOURCE_TOPOLOGY,AMBER_TOPOLOGY,HISTORY,GMX,LIBRARY.resolve(),
               original/'result.json',original/'gromacs/velocities.xvg',
               DATA/f"frame-{protocol['case_time_ps']}ps.g96",
               Path(app.__file__).resolve()]
        if 'first_followup_manifest_sha256' in protocol:
            files.append(first_followup)
        for step in baseline['comparison_steps']:
            path=original/f'native/state-{step}.json'
            expected=original_case['output_sha256'][f'native/state-{step}.json']
            if phase2.sha(path)!=expected:
                raise ValueError('original native state differs')
            files.append(path)
        pins=phase2.snapshot_sources(files,output)
        report['input_sha256']=pins
        initial=phase2.load_json((original/'native/state-0.json').read_text())
        q,v,f,box=(np.asarray(initial[k],dtype=float) for k in
                   ('positions_nm','velocities_nm_ps','forces_kj_mol_nm','box_nm'))
        if (q.shape!=(32512,3) or v.shape!=q.shape or f.shape!=q.shape or box.shape!=(3,)
                or not all(np.isfinite(a).all() for a in (q,v,f,box))):
            raise ValueError('invalid original phase space')
        source=source_system('popc')
        system=mm.System()
        masses=[]
        for i in range(source.getNumParticles()):
            mass=source.getParticleMass(i)
            system.addParticle(mass)
            masses.append(mass.value_in_unit(unit.dalton))
        masses=np.asarray(masses)
        if np.any(masses<=0):
            raise ValueError('invalid masses')
        with HISTORY.open() as stream:
            header=phase2.load_json(next(stream))
        targets=np.asarray(header['targets'])
        if targets.shape!=(25856,3):
            raise ValueError('unexpected constraint count')
        pairs,lengths=targets[:,:2].astype(int),targets[:,2]/10
        for (a,b),d in zip(pairs,lengths):
            system.addConstraint(int(a),int(b),float(d)*unit.nanometer)
        system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
        integrator=mm.VerletIntegrator(.001*unit.picosecond)
        context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
        context.setPositions(q*unit.nanometer)
        def project(velocities):
            context.setVelocities(velocities*unit.nanometer/unit.picosecond)
            context.applyVelocityConstraints(1e-10)
            return np.asarray(context.getState(getVelocities=True).getVelocities(asNumpy=True)
                              .value_in_unit(unit.nanometer/unit.picosecond))
        halfkick=.0005*f/masses[:,None]
        original_gmx_v=read_series(original/'gromacs/velocities.xvg',baseline['steps'])[0]
        predicted=project(v+halfkick)
        phase_error=float(np.max(np.abs(original_gmx_v-predicted)))
        if phase_error>protocol['initial_phase_diagnostic_max_velocity_error_nm_ps']:
            raise ValueError('half-kick does not explain the original initial velocity')
        adjusted=project(v-halfkick)
        report['phase_diagnostic']={'maximum_original_velocity_error_nm_ps':float(np.max(np.abs(original_gmx_v-v))),
                                    'maximum_error_after_predicted_halfkick_nm_ps':phase_error,
                                    'maximum_input_adjustment_nm_ps':float(np.max(np.abs(adjusted-v)))}
        del context,integrator
        gmx_dir=output/'gromacs'
        gmx_dir.mkdir()
        write_g96(DATA/f"frame-{protocol['case_time_ps']}ps.g96",q,adjusted,box,gmx_dir/'initial.g96')
        (gmx_dir/'settings.mdp').write_text(MDP)
        (gmx_dir/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
        run([GMX,'grompp','-f','settings.mdp','-c','initial.g96','-p',SOURCE_TOPOLOGY,
             '-o','run.tpr','-po','processed.mdp','-pp','processed.top','-maxwarn','0'],gmx_dir,'grompp',baseline)
        run([GMX,'mdrun','-s','run.tpr','-deffnm','run','-ntmpi','1','-ntomp','1','-nb','cpu','-noconfout'],
            gmx_dir,'mdrun',baseline)
        run([GMX,'traj','-s','run.tpr','-f','run.trr','-ox','positions.xvg','-ov','velocities.xvg',
             '-of','forces.xvg','-xvg','none','-fp'],gmx_dir,'traj',baseline,'0\n')
        qg,vg,fg=(read_series(gmx_dir/f'{name}.xvg',baseline['steps']) for name in ('positions','velocities','forces'))
        errors=[]
        for pos in qg:
            d=pos[pairs[:,0]]-pos[pairs[:,1]]
            d-=box*np.rint(d/box)
            errors.append(float(np.max(np.abs(np.linalg.norm(d,axis=1)/lengths-1))))
        limits=baseline['comparison_limits']
        rows=[]
        for step in baseline['comparison_steps']:
            state=phase2.load_json((original/f'native/state-{step}.json').read_text())
            nq,nv,nf=(np.asarray(state[k],dtype=float) for k in ('positions_nm','velocities_nm_ps','forces_kj_mol_nm'))
            dq=nq-qg[step]
            dq-=box*np.rint(dq/box)
            force=comparison(nf,fg[step],limits['force_component_absolute_kj_mol_nm'],limits['force_component_relative'])
            row={'step':step,'position_max_abs_nm':float(np.max(np.abs(dq))),
                 'velocity_max_abs_nm_ps':float(np.max(np.abs(nv-vg[step]))),
                 'force_comparison_on_separate_trajectories':force}
            row['passed']=(row['position_max_abs_nm']<=limits['position_max_abs_nm']
                           and row['velocity_max_abs_nm_ps']<=limits['velocity_max_abs_nm_ps']
                           and force['components_above_limit']==0)
            rows.append(row)
        report['checks']=rows
        report['gromacs_max_relative_constraint_error']=max(errors)
        if any(phase2.sha(path)!=digest for path,digest in pins.items()):
            raise ValueError('follow-up input changed during run')
        passed=all(r['passed'] for r in rows) and max(errors)<=limits['constraint_relative']
        report['status']='phase_followup_screens_passed' if passed else 'phase_followup_screens_unresolved'
        report['output_sha256']={str(p.relative_to(output)):phase2.sha(p) for p in output.rglob('*')
                                 if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure']=str(error)
    phase2.write_json(output/'manifest.json',report)
    print(json.dumps({k:report.get(k) for k in ('status','failure','phase_diagnostic','checks')},allow_nan=False),flush=True)
    return int(report['status']=='failed')


if __name__=='__main__':
    raise SystemExit(main())
