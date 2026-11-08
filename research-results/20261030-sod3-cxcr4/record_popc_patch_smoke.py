#!/usr/bin/env python3
"""Summarize retained POPC smoke evidence after explicit CLI verification."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--source-topology', required=True, type=Path)
    parser.add_argument('--source-coordinates', required=True, type=Path)
    args = parser.parse_args()
    source_top_pin = 'fe563e68ad5a6759b1279c483ec4be77580bfdca570bac07d2322fa6d2a56959'
    source_crd_pin = '5ec34d5a49f208af18b20eaeb97276bd5737e3c8bf6ef265f20fde3718b3e702'
    if sha(args.source_topology) != source_top_pin or sha(args.source_coordinates) != source_crd_pin:
        raise ValueError('raw GROMACS source differs from conversion pins')
    base = args.archive
    fixture = load(base/'fixture/fixture.json')
    record = load(base/'attempt/record.json')
    verify = load(base/'verify.json')
    analysis = load(base/'analysis-result.json')
    inspection = load(base/'cell-inspection.json')
    constraint = load(base/'constraint-audit.json')
    audit = load(base/'fixture-audit.json')
    run = load(base/'capture-resource.json')
    preparation = load(base/'preparation-resource.json')
    normal = load(base/'static-comparison.json')
    tight = load(base/'static-comparison-tight.json')
    source_hash = sha(base/'attempt/record.json')
    analysis_hash = sha(base/'analysis/record.json')
    capture_hash = sha(base/'attempt/capture.json')
    trajectory_hash = sha(base/'attempt/outputs/popc-smoke.trr')
    export_hash = sha(base/'cell-export.json')
    if (record['state'] != 'completed' or record['completed_steps'] != 2 or
            record['capture']['sha256'] != capture_hash or record['outputs'][0]['sha256'] != trajectory_hash or
            verify['status'] != 'ok' or verify['detail']['record_sha256'] != source_hash or
            analysis['status'] != 'ok' or analysis['detail']['record_sha256'] != source_hash or
            inspection['status'] != 'ok' or inspection['export_sha256'] != export_hash or
            inspection['source']['record_sha256'] != source_hash or
            inspection['source']['analysis_record_sha256'] != analysis_hash or
            inspection['source']['capture_sha256'] != capture_hash or
            inspection['source']['trajectory_sha256'] != trajectory_hash or
            constraint['capture_sha256'] != capture_hash or audit['status'] != 'passed' or
            run['exit_code'] != 0 or run['timed_out'] or preparation['exit_code'] != 0 or preparation['timed_out']):
        raise ValueError('retained smoke evidence is incomplete or inconsistent')
    for path, key in ((base/'fixture/popc-smoke.prmtop', 'topology_sha256'),
                      (base/'fixture/popc-smoke.inpcrd', 'coordinates_sha256'),
                      (base/'source-full.prmtop', 'source_topology_sha256'),
                      (base/'source-full.inpcrd', 'source_coordinates_sha256')):
        if sha(path) != fixture[key]:
            raise ValueError(f'fixture identity differs: {path}')
    for item, snapshot in ((normal, 'gumol-snapshot.txt'), (tight, 'gumol-snapshot-tight.txt')):
        if (item['topology_sha256'] != fixture['topology_sha256'] or
                item['coordinates_sha256'] != fixture['coordinates_sha256'] or
                item['gumol_snapshot_sha256'] != sha(base/snapshot)):
            raise ValueError('static comparison identity differs')
    warning_lines = [line for line in (base/'capture.stderr').read_text().splitlines() if '[warning]' in line]
    groups = {name: sum(f'no potential defined for the {name} ' in line for line in warning_lines)
              for name in ('pair', 'bond', 'angle', 'dihedral angle')}
    root = Path(__file__).resolve().parents[2]
    paths = ['research-results/20261030-sod3-cxcr4/convert_popc_pairs.py',
             'research-results/20261030-sod3-cxcr4/prepare_popc_smoke_patch.py',
             'research-results/20261030-sod3-cxcr4/audit_popc_smoke_patch.py',
             'research-results/20261030-sod3-cxcr4/audit_popc_smoke_constraints.py',
             'research-results/20261030-sod3-cxcr4/compare_popc_smoke_static.py',
             'research-results/20261030-sod3-cxcr4/measure_smoke_command.py',
             'research-results/20261030-sod3-cxcr4/record_popc_patch_smoke.py',
             'research-results/20261030-sod3-cxcr4/audit_pairs_nb.py',
             'research-results/20261030-sod3-cxcr4/audit_popc_topology.py',
             'research-results/20261030-sod3-cxcr4/test_popc_smoke_preparation.py',
             'examples/amber_snapshot.rs',
             'src/run_record.rs', 'src/run_record/diagnostic.rs', 'src/run_record/diagnostic/offline.rs',
             'gumol-input/src/verified_amber.rs', 'gumol-sim/src/md/synchronized_experimental.rs',
             'gumol-core/src/energy/global/ewald.rs', 'Cargo.lock']
    summary = {'schema_version': 1, 'kind': 'popc-patch-engineering-smoke-evidence',
               'status': 'capture_and_integrity_checks_completed_physical_issues_open',
               'scientific_gate': 'not evaluated',
               'archive_path': str(base.resolve()),
               'trust': 'Self-derived local hashes are not independent authentication; retained data and same recorded executable are needed to reverify.',
               'source_gromacs_sha256': {'topology': source_top_pin, 'coordinates': source_crd_pin},
               'fixture': {k: fixture[k] for k in ('atoms', 'lipids', 'waters', 'leaflet_counts_by_source_phosphorus_z_median',
                    'cell_angstrom', 'initial_minimum_inter_molecular_heavy_atom_distance_angstrom',
                    'relaxed_minimum_inter_molecular_heavy_atom_distance_angstrom', 'minimization',
                    'retained_nonbonded_exceptions', 'exception_max_parameter_difference',
                    'source_topology_sha256', 'source_coordinates_sha256', 'topology_sha256', 'coordinates_sha256')},
               'fixture_manifest_sha256': sha(base/'fixture/fixture.json'), 'fixture_audit': audit,
               'preparation_resources': {'wall_seconds': preparation['wall_seconds'], 'max_child_rss_kib_linux': preparation['max_child_rss_kib_linux']},
               'capture_resources': {'wall_seconds': run['wall_seconds'], 'max_child_rss_kib_linux': run['max_child_rss_kib_linux'],
                                     'rayon_threads': 4, 'scope': run['rss_scope']},
               'identities': {'executable_sha256': record['executable']['sha256'], 'record_sha256': source_hash,
                              'capture_sha256': capture_hash, 'trajectory_sha256': trajectory_hash,
                              'analysis_record_sha256': analysis_hash, 'cell_export_sha256': export_hash},
               'workspace_file_sha256_at_recording': {path: sha(root/path) for path in paths},
               'snapshot_example_executable_sha256_at_recording': sha(root/'target/release/examples/amber_snapshot'),
               'capture_warnings': {'total': len(warning_lines), 'by_message_kind': groups,
                   'note': 'Type-based System.check does not inspect index-addressed Amber bonded potentials; zero-LJ hydrogen pairs also trigger warnings. Do not infer complete force-field validation.'},
               'cell_frames': inspection['frames'], 'constraint_geometry': constraint,
               'exploratory_static_comparisons': [normal, tight],
               'limitations': 'Artificial cropped seam, asymmetric leaflets, diagnostic pressure settings and 0.2 fs duration; not an equilibrated or production membrane. Static comparisons share the Amber import and have no prospectively specified acceptance limits.'}
    data = json.dumps(summary, indent=2, allow_nan=False) + '\n'
    with args.output.open('x') as file:
        file.write(data)
    print(json.dumps({'status': summary['status'], 'path': str(args.output), 'sha256': sha(args.output)}, indent=2))


if __name__ == '__main__':
    main()
