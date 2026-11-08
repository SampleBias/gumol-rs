#!/usr/bin/env python3
"""Exercise five short real variable Amber captures through the POPC adapter."""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from screen_popc_verified import assemble, read_export

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / 'target/release/gumol'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(*args):
    result = subprocess.run([str(BINARY), '--output-format', 'json', *map(str,args)],capture_output=True,check=False)
    if result.returncode:
        raise RuntimeError(f'command failed {args}\n{result.stdout.decode()}\n{result.stderr.decode()}')
    return result.stdout


def main():
    if not BINARY.is_file():
        raise RuntimeError('build target/release/gumol first')
    inputs=[Path(__file__).resolve(),ROOT/'Cargo.toml',ROOT/'Cargo.lock',ROOT/'tests/agent-cli.rs',
            ROOT/'research-results/20261030-sod3-cxcr4/screen_popc_verified.py',
            ROOT/'research-results/20261030-sod3-cxcr4/screen_popc_area.py',
            ROOT/'research-results/20261030-sod3-cxcr4/gates/20261108/phase-02-engine/VARIABLE_CELL_EXPORT_V2_PROTOCOL.md',
            ROOT/'gumol-core/Cargo.toml',ROOT/'gumol-sim/Cargo.toml',ROOT/'gumol-input/Cargo.toml']
    for directory in (ROOT/'src',ROOT/'gumol-core/src',ROOT/'gumol-sim/src',ROOT/'gumol-input/src'):
        inputs.extend(sorted(directory.rglob('*.rs')))
    input_hashes={str(path.relative_to(ROOT)):sha(path) for path in inputs}
    binary_hash=sha(BINARY)
    with tempfile.TemporaryDirectory(prefix='gumol-popc-variable-real-') as directory:
        base=Path(directory)
        floats=lambda values: ''.join(f'{v:16.8E}' for v in values)+'\n'
        ints=lambda values: ''.join(f'{v:8d}' for v in values)+'\n'
        fields=[('CHARGE','5E16.8',floats([0.]*4)),('MASS','5E16.8',floats([12.,1.,12.,1.])),
                ('ATOM_TYPE_INDEX','10I8',ints([1]*4)),('NONBONDED_PARM_INDEX','10I8',ints([1])),
                ('BOND_FORCE_CONSTANT','5E16.8',floats([100.])),('BOND_EQUIL_VALUE','5E16.8',floats([1.])),
                ('BONDS_WITHOUT_HYDROGEN','10I8',ints([0,3,1,6,9,1])),('LENNARD_JONES_ACOEF','5E16.8',floats([0.])),
                ('LENNARD_JONES_BCOEF','5E16.8',floats([0.])),('AMBER_ATOM_TYPE','20a4','CT  CT  CT  CT  \n')]
        (base/'system.prmtop').write_text('%FLAG TITLE\n%FORMAT(20a4)\ntest\n'+''.join(f'%FLAG {name}\n%FORMAT({fmt})\n{content}' for name,fmt,content in fields))
        (base/'system.inpcrd').write_text('dimers\n       4\n  14.6000000 0.0 0.0  -14.4000000 0.0 0.0  5.0 5.0 5.0  6.0 5.0 5.0\n   0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n   30.0 30.0 30.0 90.0 90.0 90.0\n')
        selections=base/'selections.toml'
        selections.write_text("timestep = '1 fs'\nblock = '1 fs'\n[[observable]]\nname = 'pair'\nkind = 'distance'\nfirst = 0\nsecond = 1\n")
        manifest={'schema_version':1,'temperature_k':303.15,'leaflet_lipid_counts':[64,64],'replicas':[]}
        evidence=[]
        for i in range(5):
            name=f'variable-{i}'
            config=base/f'{name}.toml'
            config.write_text(f"""[input]
version = 1
[[systems]]
amber_prmtop = 'system.prmtop'
amber_inpcrd = 'system.inpcrd'
velocities = {{init = '303.15 K', seed = {11+i}}}
[[simulations]]
nsteps = 2
outputs = [{{type = 'Trajectory', file = '{name}.trr', frequency = 1}}]
[simulations.propagator]
type = 'MolecularDynamics'
timestep = '1 fs'
integrator = {{type = 'VelocityVerlet', constraints = 'hydrogen-bonds'}}
thermostat = {{type = 'CSVR', temperature = '303.15 K', timestep = 100, seed = {31+i}}}
""")
            attempt,analysis=base/f'{name}-attempt',base/f'{name}-analysis'
            run('isolated-run','--capture-final','--experimental-variable-cell','--run-id',name,'--attempt-id','1','--attempt',attempt,config)
            run('offline-analysis','--attempt',attempt,'--selections',selections,'--output',analysis,'--accept-stored-coordinates')
            source_pin,analysis_pin=sha(attempt/'record.json'),sha(analysis/'record.json')
            raw=run('verified-variable-cell-series','--analysis',analysis,'--record-sha256',source_pin,'--analysis-record-sha256',analysis_pin)
            export=base/f'{name}.json'
            export.write_bytes(raw)
            export_hash=sha(export)
            info,frames,_=read_export(export,export_hash)
            if len(frames)!=2 or info['record_sha256']!=source_pin or info['analysis_record_sha256']!=analysis_pin:
                raise AssertionError('source pins or frame count differ')
            if frames[0]['a_angstrom'][0] == frames[1]['a_angstrom'][0]:
                raise AssertionError('fixture does not change cell')
            manifest['replicas'].append({'id':name,'seed':11+i,'equilibration_end_ps':0.,'cell_export':export.name,'cell_export_sha256':export_hash})
            evidence.append({'id':name,'frames':len(frames),'source_record_sha256':source_pin,
                             'analysis_record_sha256':analysis_pin,'export_sha256':export_hash})
        try:
            assemble(manifest,base)
        except ValueError as error:
            if '50 ns' not in str(error):
                raise
            rejection=str(error)
        else:
            raise AssertionError('short captures must not pass the 50 ns screen')
        if sha(BINARY)!=binary_hash or any(sha(ROOT/path)!=digest for path,digest in input_hashes.items()):
            raise ValueError('source or binary changed during the smoke test')
        print(json.dumps({'status':'passed','captures':evidence,'short_trajectory_rejection':rejection,
            'input_sha256':input_hashes,'binary_sha256':binary_hash,'test_script_sha256':sha(Path(__file__)),
            'adapter_sha256':sha(Path(__file__).with_name('screen_popc_verified.py')),
            'numeric_screen_sha256':sha(Path(__file__).with_name('screen_popc_area.py')),
            'pins':'self-derived for smoke test; not independent authentication',
            'fixture':'two dimers; caller-supplied lipid counts do not describe this fixture',
            'membrane_gate':'not evaluated'},indent=2))

if __name__=='__main__':
    main()
