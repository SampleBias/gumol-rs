#!/usr/bin/env python3
"""Analyze bounded structural observables in the published POPC trajectory."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import phase2
from phase2_compare_popc_short_dynamics import DATA, GMX, PROTOCOL as BASE_PROTOCOL, run

ROOT = phase2.ROOT
PROTOCOL = ROOT/'research-results/20261030-sod3-cxcr4/gates/20261109/phase-02-build/published-popc-structure-protocol-v1.json'


def circular_mean(values, length):
    angles = values * (2*np.pi/length)
    mean = np.mean(np.exp(1j*angles))
    if abs(mean) < 0.1:
        raise ValueError('leaflet phosphorus positions have no clear circular mean')
    return float(np.angle(mean)*length/(2*np.pi) % length)


def split_leaflets(z, length):
    wrapped = np.mod(z, length)
    sorted_values = np.sort(wrapped)
    gaps = np.diff(np.r_[sorted_values, sorted_values[0]+length])
    start = sorted_values[(int(np.argmax(gaps))+1) % len(z)]
    order = np.argsort((wrapped-start) % length)
    return order[:64], order[64:]


def block_stats(values):
    values = np.asarray(values)
    if values.shape != (401,) or not np.isfinite(values).all():
        raise ValueError('invalid 401-frame observable')
    means = values[:400].reshape(8, 50).mean(axis=1)
    return {'mean_400_samples': float(values[:400].mean()),
            'first_200ns_mean': float(values[:200].mean()),
            'last_200ns_mean': float(values[200:400].mean()),
            'block_means': means.tolist(),
            'block_standard_error_descriptive': float(means.std(ddof=1)/np.sqrt(8))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    protocol = phase2.load_json(PROTOCOL.read_text())
    base = phase2.load_json(BASE_PROTOCOL.read_text())
    inputs = [(DATA/'POPC.xtc', 'trajectory_sha256'), (DATA/'POPC.tpr', 'tpr_sha256'),
              (DATA/'box.xvg', 'box_series_sha256')]
    for path, key in inputs:
        if phase2.sha(path) != protocol[key]:
            raise ValueError(f'published input differs: {path}')
    if phase2.sha(GMX) != base['gromacs_binary_sha256']:
        raise ValueError('GROMACS binary differs')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    report = {'schema_version': 1, 'status': 'failed', 'scope': protocol['scope'],
              'input_sha256': {str(path): protocol[key] for path, key in inputs}}
    try:
        source = DATA/'frame-100000ps.g96'
        lines = source.read_text().splitlines()
        first = lines.index('POSITION') + 1
        end = lines.index('END', first)
        residues = {}
        for i, line in enumerate(lines[first:end]):
            fields = line.split()
            resid, resname, atom = int(fields[0]), fields[1], fields[2]
            residues.setdefault((resid, resname), {})[atom] = i
        phosphorus = [atoms['P31'] for (_, name), atoms in residues.items() if name == 'PC']
        if len(phosphorus) != 128:
            raise ValueError('unexpected phosphorus count')
        pairs = {}
        for chain in ('PA', 'OL'):
            group = [atoms for (_, name), atoms in residues.items() if name == chain]
            if len(group) != 128:
                raise ValueError(f'unexpected residue count for {chain}')
            for site, carbon, hydrogen in ((4, 'C14', 'H4R'), (8, 'C18', 'H8R'),
                                            (12, 'C112', 'H12R')):
                pairs[f'{chain}_C{site}'] = [(a[carbon], a[hydrogen]) for a in group]
        chosen = sorted(set(phosphorus + [i for group in pairs.values() for pair in group for i in pair]))
        if len(chosen) != 1664:
            raise ValueError('unexpected atom selection')
        lookup = {atom: i for i, atom in enumerate(chosen)}
        index = output/'selected.ndx'
        index.write_text('[ Selected ]\n'+'\n'.join(' '.join(str(x+1) for x in chosen[i:i+15])
                                                   for i in range(0, len(chosen), 15))+'\n')
        pins = phase2.snapshot_sources([Path(__file__).resolve(), ROOT/'scripts/phase2.py',
                                        ROOT/'scripts/phase2_compare_popc_short_dynamics.py',
                                        PROTOCOL, BASE_PROTOCOL, source, GMX], output)
        report['source_sha256'] = pins
        run([GMX, 'traj', '-s', DATA/'POPC.tpr', '-f', DATA/'POPC.xtc', '-n', index,
             '-ox', 'selected.xvg', '-dt', '1000', '-xvg', 'none', '-fp'],
            output, 'traj', protocol, '0\n')
        samples = np.loadtxt(output/'selected.xvg')
        boxes = np.loadtxt(DATA/'box.xvg')[::10]
        times = np.arange(100000, 500001, 1000)
        if (samples.shape != (401, 1+3*len(chosen)) or boxes.shape != (401, 7)
                or not np.isfinite(samples).all() or not np.isfinite(boxes).all()
                or not np.array_equal(samples[:, 0], times) or not np.array_equal(boxes[:, 0], times)
                or not np.allclose(boxes[:, 4:], 0, atol=1e-8)):
            raise ValueError('sample times, data shape, or orthorhombic box differ')
        pos = samples[:, 1:].reshape(401, len(chosen), 3)
        phos = pos[:, [lookup[i] for i in phosphorus], 2]
        left, right = split_leaflets(phos[0], boxes[0, 3])
        thickness, misassigned = [], []
        for i in range(401):
            lz = boxes[i, 3]
            a, b = circular_mean(phos[i, left], lz), circular_mean(phos[i, right], lz)
            distance = (b-a+lz/2) % lz-lz/2
            thickness.append(abs(distance))
            da = np.abs((phos[i]-a+lz/2) % lz-lz/2)
            db = np.abs((phos[i]-b+lz/2) % lz-lz/2)
            misassigned.append(int(np.count_nonzero(da[left] > db[left])
                                   + np.count_nonzero(db[right] > da[right])))
        observables = {'area_per_lipid_nm2': boxes[:, 1]*boxes[:, 2]/64,
                       'phosphorus_leaflet_separation_nm': np.asarray(thickness)}
        for name, atom_pairs in pairs.items():
            ci = [lookup[pair[0]] for pair in atom_pairs]
            hi = [lookup[pair[1]] for pair in atom_pairs]
            delta = pos[:, hi, :]-pos[:, ci, :]
            cell = boxes[:, None, 1:4]
            delta -= cell*np.rint(delta/cell)
            norm2 = np.sum(delta**2, axis=2)
            if np.min(norm2) < .005 or np.max(norm2) > .02:
                raise ValueError(f'invalid C-H bond geometry for {name}')
            observables[f'signed_ch_order_{name}'] = np.mean((3*delta[:, :, 2]**2/norm2-1)/2, axis=1)
        with (output/'observables.csv').open('x', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['time_ps', *observables])
            for i, time in enumerate(times):
                writer.writerow([time, *[v[i] for v in observables.values()]])
        report['observables'] = {name: block_stats(values) for name, values in observables.items()}
        report['max_phosphorus_nearer_opposite_leaflet_mean'] = max(misassigned)
        report['sample_count'] = len(times)
        if any(phase2.sha(path) != digest for path, digest in pins.items()):
            raise ValueError('analysis input changed')
        if any(phase2.sha(path) != protocol[key] for path, key in inputs):
            raise ValueError('published input changed')
        report['status'] = 'reference_structure_analyzed'
        report['output_sha256'] = {str(p.relative_to(output)): phase2.sha(p) for p in output.rglob('*')
                                   if p.is_file() and 'sources' not in p.relative_to(output).parts}
    except Exception as error:
        report['failure'] = str(error)
    phase2.write_json(output/'manifest.json', report)
    print(json.dumps({'status': report['status'], 'failure': report.get('failure'),
                      'observables': report.get('observables')}), flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    raise SystemExit(main())
