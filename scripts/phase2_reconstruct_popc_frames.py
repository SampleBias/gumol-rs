#!/usr/bin/env python3
"""Reconstruct constraint-consistent published POPC frames without dynamics."""
import argparse
import json
from pathlib import Path

import numpy as np
import phase2
import phase2_geometry as geometry
from phase2_membrane_reference import source_system
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-frame-reconstruction-protocol-v1.json'
DATA = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111'
HISTORY = ROOT/'dev_archive/generated/phase2-hf-popc-pilot-v2-20261110/output/pilot/constraints.jsonl'
TOPOLOGY = ROOT/'dev_archive/generated/phase2-build/full-popc-source/popc-pairs-normalized.prmtop'


def write_amber_coordinates(path, positions, box):
    """Write an Amber restart containing coordinates and orthorhombic cell."""
    values = (np.asarray(positions)*10).reshape(-1)
    if not np.isfinite(values).all() or np.max(np.abs(values)) >= 10000:
        raise ValueError('coordinates cannot be represented in restart format')
    with path.open('x') as stream:
        stream.write('published POPC geometry after constraint projection\n')
        stream.write(f'{len(positions):6d}  0.0000000e+00\n')
        for offset in range(0, len(values), 6):
            stream.write(''.join(f'{x:12.7f}' for x in values[offset:offset+6])+'\n')
        stream.write(''.join(f'{x:12.7f}' for x in [*(np.asarray(box)*10),90.,90.,90.])+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    audit_path = DATA/'geometry-audit/manifest.json'
    for p,key in ((audit_path,'geometry_audit_sha256'),(HISTORY,'constraint_history_sha256'),
                  (TOPOLOGY,'topology_sha256')):
        if phase2.sha(p) != protocol[key]:
            raise ValueError(f'input checksum differs: {p}')
    audit = phase2.load_json(audit_path.read_text())
    if audit['status'] != 'published_frames_geometry_audited':
        raise ValueError('source frame audit did not complete')
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version':1, 'status':'failed', 'cases':[], 'scope':protocol['scope']}
    try:
        import openmm as mm
        from openmm import app, unit
        inputs = [Path(__file__).resolve(), ROOT/'scripts/phase2.py', ROOT/'scripts/phase2_geometry.py',
                  ROOT/'scripts/phase2_popc_reference_geometry_audit.py', ROOT/'scripts/phase2_membrane_reference.py',
                  PROTOCOL, audit_path, HISTORY, TOPOLOGY, Path(app.__file__).resolve()]
        for t in protocol['frame_times_ps']:
            source = DATA/f'frame-{t}ps.g96'
            row = next(x for x in audit['frames'] if x['time_ps']==t)
            if phase2.sha(source) != row['frame_sha256'] or not row['atom_order_matches_source']:
                raise ValueError('published frame differs from geometry audit')
            inputs.append(source)
        pins = phase2.snapshot_sources(inputs, output)
        report['input_sha256'] = pins
        with HISTORY.open() as stream:
            header = phase2.load_json(next(stream))
        targets = np.asarray(header['targets'], dtype=float)
        if targets.shape != (protocol['constraints'],3):
            raise ValueError('constraint target count differs')
        pairs = targets[:,:2].astype(int)
        lengths = targets[:,2]/10
        source = source_system('popc')
        if source.getNumParticles() != protocol['atoms']:
            raise ValueError('topology atom count differs')
        bonds = []
        for force in source.getForces():
            if isinstance(force, mm.HarmonicBondForce):
                for i in range(force.getNumBonds()):
                    a,b,*_ = force.getBondParameters(i)
                    bonds.append((int(a),int(b)))
        system = mm.System()
        for i in range(source.getNumParticles()):
            system.addParticle(source.getParticleMass(i))
        for (a,b),length in zip(pairs,lengths):
            system.addConstraint(int(a),int(b),float(length)*unit.nanometer)
        for time_ps in protocol['frame_times_ps']:
            initial,_,box = frame(DATA/f'frame-{time_ps}ps.g96')
            whole,_ = geometry.whole_molecules(initial,box,bonds)
            system.setDefaultPeriodicBoxVectors(*(mm.Vec3(*(np.eye(3)[i]*box[i]))*unit.nanometer for i in range(3)))
            integrator = mm.VerletIntegrator(.001*unit.picosecond)
            context = mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
            context.setPositions(whole*unit.nanometer)
            context.applyConstraints(1e-10)
            q = np.asarray(context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer))
            del context, integrator
            displacement = q-initial
            displacement -= box*np.rint(displacement/box)
            norms = np.linalg.norm(displacement,axis=1)
            before = geometry.constraint_error(initial,box,pairs,lengths)
            after = geometry.constraint_error(q,box,pairs,lengths)
            case_dir = output/str(time_ps)
            case_dir.mkdir()
            phase2.write_json(case_dir/'frame.json', {'schema_version':1, 'kind':'constraint-projected-geometry-not-restart',
                              'source_time_ps':time_ps, 'positions_nm':q.tolist(), 'box_nm':box.tolist()})
            write_amber_coordinates(case_dir/'frame.inpcrd',q,box)
            readback = app.AmberInpcrdFile(str(case_dir/'frame.inpcrd'))
            serialized = np.asarray(readback.positions.value_in_unit(unit.nanometer))
            serialized_error = geometry.constraint_error(serialized,box,pairs,lengths)
            limits = protocol['geometry_limits']
            case = {'time_ps':time_ps, 'original_max_relative_constraint_error':before,
                    'projected_max_relative_constraint_error':after,
                    'serialized_max_relative_constraint_error':serialized_error,
                    'rms_atom_displacement_nm':float(np.sqrt(np.mean(norms**2))),
                    'maximum_atom_displacement_nm':float(np.max(norms)),
                    'maximum_serialization_error_nm':float(np.max(np.abs(serialized-q))),
                    'outputs':{p.name:phase2.sha(p) for p in case_dir.iterdir() if p.is_file()}}
            case['passed'] = (max(after,serialized_error) <= limits['maximum_relative_constraint_error']
                              and case['maximum_atom_displacement_nm'] <= limits['maximum_atom_displacement_nm']
                              and case['rms_atom_displacement_nm'] <= limits['rms_atom_displacement_nm'])
            report['cases'].append(case)
            print(json.dumps(case),flush=True)
        if any(phase2.sha(path)!=digest for path,digest in pins.items()):
            raise ValueError('reconstruction input changed')
        report['status'] = ('reconstructed_geometry_screens_passed'
                            if all(c['passed'] for c in report['cases']) else 'reconstruction_screens_unresolved')
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json',report)
    print(json.dumps({'status':report['status'],'failure':report.get('failure')}),flush=True)
    return int(report['status']=='failed')


if __name__ == '__main__':
    raise SystemExit(main())
