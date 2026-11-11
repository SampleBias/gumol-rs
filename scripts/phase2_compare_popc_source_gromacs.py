#!/usr/bin/env python3
"""Compare projected POPC forces against the original GROMACS topology."""
import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import numpy as np
import phase2
from phase2_compare_reconstructed_popc import comparison
from phase2_popc_reference_geometry_audit import frame

ROOT = phase2.ROOT
GATE = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build'
PROTOCOL = GATE/'published-popc-gromacs-force-protocol-v1.json'
DATA = ROOT/'dev_archive/generated/phase2-zenodo-popc-reference-20261111'
TOPOLOGY = ROOT/'research-results/20261030-sod3-cxcr4/source/zenodo-popc.top'
GMX = Path('/home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/bin.AVX2_256/gmx_d')
LIBRARY = Path('/home/s4mpl3bi4s/.cache/rust-tmp/gumol-gromacs-env/lib.AVX2_256/libgromacs_d.so.9')

MDP = """integrator = md
dt = 0.001
nsteps = 0
nstxout = 1
nstvout = 0
nstfout = 1
nstenergy = 1
constraints = none
continuation = yes
comm-mode = none
cutoff-scheme = Verlet
nstlist = 1
rlist = 1.0
coulombtype = PME
rcoulomb = 1.0
coulomb-modifier = none
vdw-type = cut-off
vdw-modifier = none
rvdw = 1.0
DispCorr = no
pbc = xyz
pme-order = 6
fourierspacing = {spacing}
ewald-rtol = 1e-9
tcoupl = no
pcoupl = no
gen-vel = no
define = -DFLEXIBLE
"""


def write_projected_g96(original, positions, destination):
    lines = original.read_text().splitlines()
    begin = lines.index('POSITION')+1
    end = lines.index('END',begin)
    if end-begin != len(positions) or not np.isfinite(positions).all():
        raise ValueError('projected coordinate count or values differ')
    for i,q in enumerate(positions):
        lines[begin+i] = lines[begin+i][:24] + ''.join(f'{v:15.9f}' for v in q)
    with destination.open('x') as stream:
        stream.write('\n'.join(lines)+'\n')


def run(command, directory, label, protocol, answer=None):
    env = dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',GMX_MAXBACKUP='-1')
    def bound():
        limit=protocol['resources']['address_limit_bytes']
        resource.setrlimit(resource.RLIMIT_AS,(limit,limit))
    started = time.monotonic()
    with (directory/f'{label}.stdout').open('x') as out,(directory/f'{label}.stderr').open('x') as err:
        child = subprocess.run([str(x) for x in command],cwd=directory,env=env,input=answer,text=True,
                               stdout=out,stderr=err,timeout=protocol['resources']['wall_limit_seconds_per_command'],
                               preexec_fn=bound)
    result = {'exit_code':child.returncode,'wall_seconds':time.monotonic()-started}
    phase2.write_json(directory/f'{label}-process.json',result)
    if child.returncode:
        raise ValueError(f'{directory.name}/{label} exited {child.returncode}; see stderr')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    output = parser.parse_args().output.resolve()
    protocol = phase2.load_json(PROTOCOL.read_text())
    rec_path = DATA/'reconstructed-v1/manifest.json'
    native_path = DATA/'force-comparison-v1/manifest.json'
    for path,key in ((TOPOLOGY,'source_topology_sha256'),(rec_path,'reconstruction_manifest_sha256'),
                     (native_path,'native_force_manifest_sha256'),(GMX,'gromacs_binary_sha256'),
                     (LIBRARY,'gromacs_library_sha256')):
        if phase2.sha(path)!=protocol[key]:
            raise ValueError(f'input checksum differs: {path}')
    rec,native = (phase2.load_json(p.read_text()) for p in (rec_path,native_path))
    if rec['status']!='reconstructed_geometry_screens_passed' or native['status']!='projected_frame_force_checks_passed':
        raise ValueError('prior geometry or force comparison did not pass')
    output.mkdir(parents=True,exist_ok=False)
    report = {'schema_version':1,'status':'failed','scope':protocol['scope'],'cases':[]}
    try:
        from openmm import app,unit
        files = [Path(__file__).resolve(),ROOT/'scripts/phase2.py',
                 ROOT/'scripts/phase2_compare_reconstructed_popc.py',
                 ROOT/'scripts/phase2_popc_reference_geometry_audit.py',
                 PROTOCOL,TOPOLOGY,rec_path,native_path,GMX,LIBRARY.resolve()]
        for t in protocol['frame_times_ps']:
            rec_case = next(c for c in rec['cases'] if c['time_ps']==t)
            native_case = next(c for c in native['cases'] if c['time_ps']==t)
            coords = DATA/'reconstructed-v1'/str(t)/'frame.inpcrd'
            native_force = DATA/'force-comparison-v1'/str(t)/'native/stdout'
            if (phase2.sha(coords)!=rec_case['outputs']['frame.inpcrd']
                    or phase2.sha(native_force)!=native_case['output_sha256']['native/stdout']):
                raise ValueError('projected coordinates or native force bytes differ')
            files.extend([coords,native_force,DATA/f'frame-{t}ps.g96'])
        pins = phase2.snapshot_sources(files,output)
        report['input_sha256'] = pins
        version = subprocess.check_output([str(GMX),'--version'],text=True,stderr=subprocess.STDOUT,timeout=30)
        if 'GROMACS version:     2024.5' not in version or 'Precision:           double' not in version:
            raise ValueError('unexpected GROMACS version or precision')
        (output/'gromacs-version.txt').write_text(version)
        for t in protocol['frame_times_ps']:
            case_dir = output/str(t)
            case_dir.mkdir()
            coordinates = DATA/'reconstructed-v1'/str(t)/'frame.inpcrd'
            inp = app.AmberInpcrdFile(str(coordinates))
            q = np.asarray(inp.positions.value_in_unit(unit.nanometer))
            box = np.asarray(inp.boxVectors.value_in_unit(unit.nanometer))
            original = DATA/f'frame-{t}ps.g96'
            g96 = case_dir/'projected.g96'
            write_projected_g96(original,q,g96)
            readback,_,readback_box = frame(g96)
            if (q.shape != (32512,3) or np.max(np.abs(readback-q)) > 1e-9
                    or np.max(np.abs(np.diag(box)-readback_box)) > 1e-8):
                raise ValueError('GROMACS coordinate round trip differs')
            refs = {}
            for level,spacing in (('coarse','0.03'),('fine','0.025')):
                d = case_dir/level
                d.mkdir()
                (d/'settings.mdp').write_text(MDP.format(spacing=spacing))
                (d/'residuetypes.dat').write_text('PA Other\nPC Other\nOL Other\nWAT Water\n')
                run([GMX,'grompp','-f','settings.mdp','-c',g96,'-p',TOPOLOGY,
                     '-o','run.tpr','-po','processed.mdp','-pp','processed.top','-maxwarn','0'],d,'grompp',protocol)
                run([GMX,'mdrun','-s','run.tpr','-deffnm','run','-ntmpi','1','-ntomp','1','-nb','cpu','-noconfout'],d,'mdrun',protocol)
                run([GMX,'traj','-s','run.tpr','-f','run.trr','-of','forces.xvg','-xvg','none','-fp'],d,'traj',protocol,'0\n')
                vector = np.loadtxt(d/'forces.xvg')
                if vector.shape != (1+3*32512,) or not np.isfinite(vector).all():
                    raise ValueError('invalid GROMACS force output')
                refs[level] = vector[1:].reshape((32512,3))
            native_capture = phase2.load_json((DATA/'force-comparison-v1'/str(t)/'native/stdout').read_text())
            actual = np.asarray(native_capture['forces_kj_mol_nm'])
            f,m = protocol['force_limits'],protocol['mesh_convergence_limits']
            direct = comparison(actual,refs['fine'],f['absolute_kj_mol_nm'],f['relative'])
            mesh = comparison(refs['coarse'],refs['fine'],m['absolute_kj_mol_nm'],m['relative'])
            case = {'time_ps':t,'force_comparison':direct,'mesh_convergence':mesh}
            case['passed'] = direct['components_above_limit']==0 and mesh['components_above_limit']==0
            case['output_sha256'] = {str(p.relative_to(case_dir)):phase2.sha(p) for p in case_dir.rglob('*') if p.is_file()}
            report['cases'].append(case)
            phase2.write_json(case_dir/'result.json',case)
            print(json.dumps(case),flush=True)
        if any(phase2.sha(path)!=digest for path,digest in pins.items()):
            raise ValueError('GROMACS comparison input changed')
        report['status'] = ('original_topology_force_checks_passed' if all(c['passed'] for c in report['cases'])
                            else 'original_topology_force_checks_unresolved')
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json',report)
    print(json.dumps({'status':report['status'],'failure':report.get('failure')}),flush=True)
    return int(report['status']=='failed')


if __name__ == '__main__':
    raise SystemExit(main())
