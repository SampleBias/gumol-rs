#!/usr/bin/env python3
"""Audit merged Amber bonded terms against source and direct peptide XML."""
from collections import defaultdict
import json
from pathlib import Path
import resource

import numpy as np
import openmm as mm
from openmm import app, unit

import assemble_walp23_popc as assembly
import validate_popc_source_gromacs as base

ROOT, GATE = base.ROOT, base.GATE
PRIOR = GATE/'walp23-popc-static-reference.json'
ASSEMBLY_REPORT = GATE/'walp23-popc-exception-repair.json'
PROTOCOL = GATE/'WALP23_POPC_XML_BONDED_AUDIT_PROTOCOL.md'
OUT = ROOT/'dev_archive/generated/walp23-popc-exception-repair-20261108'
PEPTIDE = GATE/'walp23-cleaned-scaffold.pdb'
REPORT = GATE/'walp23-popc-xml-bonded-audit.json'
DATA = Path(app.__file__).resolve().parent/'data/amber14/protein.ff14SB.xml'


def peptide_terms():
    pdb = app.PDBFile(str(PEPTIDE))
    caps = [r for r in pdb.topology.residues() if r.name == 'NH2']
    if len(caps) != 1:
        raise ValueError('terminal amide missing')
    caps[0].name = 'NHE'
    system = app.ForceField('amber14/protein.ff14SB.xml').createSystem(
        pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False)
    terms = defaultdict(list)
    for force in system.getForces():
        if isinstance(force, mm.HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a, b, length, k = force.getBondParameters(i)
                terms[('bond', *sorted((int(a), int(b))))].append((length.value_in_unit(unit.nanometer),
                    k.value_in_unit(unit.kilojoule_per_mole/unit.nanometer**2)))
        elif isinstance(force, mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                a, b, c, theta, k = force.getAngleParameters(i)
                a, c = sorted((int(a), int(c)))
                terms[('angle', a, int(b), c)].append((theta.value_in_unit(unit.radian),
                    k.value_in_unit(unit.kilojoule_per_mole/unit.radian**2)))
        elif isinstance(force, mm.PeriodicTorsionForce):
            for i in range(force.getNumTorsions()):
                a, b, c, d, period, phase, k = force.getTorsionParameters(i)
                indexes = (int(a), int(b), int(c), int(d))
                terms[('torsion', *min(indexes, indexes[::-1]))].append((int(period),
                    phase.value_in_unit(unit.radian), k.value_in_unit(unit.kilojoule_per_mole)))
        elif not isinstance(force, mm.NonbondedForce):
            raise ValueError(f'unsupported peptide force {type(force).__name__}')
    return terms


def main():
    limit = 2*1024**3
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    if REPORT.exists():
        raise FileExistsError(REPORT)
    prior, assembly_report = json.loads(PRIOR.read_text()), json.loads(ASSEMBLY_REPORT.read_text())
    if prior['status'] != 'passed' or assembly_report['status'] != 'passed':
        raise ValueError('prior static comparison or assembly failed')
    files = [Path(__file__).resolve(), Path(assembly.__file__).resolve(), PROTOCOL, PRIOR, ASSEMBLY_REPORT,
             base.AMBER, OUT/'walp23-popc.prmtop', OUT/'mapping.json', PEPTIDE, DATA]
    pins = {str(p): base.sha(p) for p in files}
    result = {'schema_version': 1, 'status': 'incomplete', 'input_sha256': pins, 'failure': None}
    try:
        mapping = json.loads((OUT/'mapping.json').read_text())['retained_source_atom_indices']
        source_snapshot = assembly.topology_snapshot(base.AMBER)
        source_terms = source_snapshot[2]
        del source_snapshot
        combined_snapshot = assembly.topology_snapshot(OUT/'walp23-popc.prmtop')
        combined = combined_snapshot[2]
        del combined_snapshot
        expected = assembly.remap_terms(source_terms, {old: 373+i for i, old in enumerate(mapping)})
        for key, values in peptide_terms().items():
            expected[key].extend(values)
        matched = 0
        extras = {'bond': 0, 'angle': 0, 'torsion': 0}
        for key, values in expected.items():
            remaining = list(combined.get(key, []))
            for value in values:
                found = next((i for i, candidate in enumerate(remaining)
                              if np.allclose(value, candidate, rtol=1e-7, atol=1e-7)), None)
                if found is None:
                    raise ValueError(f'missing or changed bonded term: {key} {value}')
                remaining.pop(found)
                matched += 1
            for value in remaining:
                if abs(value[-1]) > 1e-12:
                    raise ValueError(f'extra nonzero bonded term: {key} {value}')
                extras[key[0]] += 1
        for key in combined.keys()-expected.keys():
            for value in combined[key]:
                if abs(value[-1]) > 1e-12:
                    raise ValueError(f'extra nonzero bonded term: {key} {value}')
                extras[key[0]] += 1
        if any(base.sha(p) != pins[str(p)] for p in files):
            raise ValueError('input changed during audit')
        result.update(status='passed', matched_terms=matched, extra_zero_force_terms=extras,
                      combined_terms=sum(len(v) for v in combined.values()))
    except Exception as error:
        result.update(status='failed', failure={'type': type(error).__name__, 'message': str(error)})
    with REPORT.open('x') as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write('\n')
    print(json.dumps(result, indent=2))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
