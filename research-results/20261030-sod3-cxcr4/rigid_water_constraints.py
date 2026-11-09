"""Explicitly add and audit three-site water constraints for Amber imports."""
import math

import openmm as mm
from openmm import unit


def ensure_rigid_water(system, topology):
    """Constrain H-H using existing O-H targets and the harmonic angle target.

    Require each water residue to be an isolated three-atom O/H/H molecule,
    with exactly one matching harmonic angle and both existing O-H constraints.
    Reject inconsistent existing H-H constraints and ambiguous topology.
    Return the number of waters, additions and constraints.
    """
    bonds = {tuple(sorted((a.index, b.index))) for a, b in topology.bonds()}
    neighbors = {}
    for a, b in bonds:
        neighbors.setdefault(a, set()).add(b)
        neighbors.setdefault(b, set()).add(a)
    constraints = {}
    for i in range(system.getNumConstraints()):
        a, b, distance = system.getConstraintParameters(i)
        key = tuple(sorted((int(a), int(b))))
        if key in constraints:
            raise ValueError(f'duplicate existing constraint: {key}')
        constraints[key] = distance.value_in_unit(unit.nanometer)
    angles = {}
    for force in system.getForces():
        if isinstance(force, mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                a, b, c, theta, _ = force.getAngleParameters(i)
                key = (min(int(a), int(c)), int(b), max(int(a), int(c)))
                angles.setdefault(key, []).append(theta.value_in_unit(unit.radian))
    waters, added, expected_hh = 0, 0, []
    for residue in topology.residues():
        if residue.name != 'HOH':
            continue
        atoms = list(residue.atoms())
        oxygen = [a.index for a in atoms if a.element is not None and a.element.symbol == 'O']
        hydrogen = sorted(a.index for a in atoms if a.element is not None and a.element.symbol == 'H')
        if len(atoms) != 3 or len(oxygen) != 1 or len(hydrogen) != 2:
            raise ValueError(f'unsupported water residue {residue}')
        o, (a, b) = oxygen[0], hydrogen
        oh1, oh2, hh = tuple(sorted((o, a))), tuple(sorted((o, b))), (a, b)
        if oh1 not in bonds or oh2 not in bonds or hh in bonds or oh1 not in constraints or oh2 not in constraints:
            raise ValueError(f'water bond or constraint topology differs: {residue}')
        if neighbors.get(o) != {a, b} or neighbors.get(a) != {o} or neighbors.get(b) != {o}:
            raise ValueError(f'water has an external or unexpected bond: {residue}')
        theta = angles.get((a, o, b), [])
        if len(theta) != 1 or not 0 < theta[0] < math.pi:
            raise ValueError(f'water angle is missing or ambiguous: {residue}')
        r1, r2 = constraints[oh1], constraints[oh2]
        target = math.sqrt(r1*r1+r2*r2-2*r1*r2*math.cos(theta[0]))
        if not math.isfinite(target) or target <= 0:
            raise ValueError(f'invalid water H-H target: {residue}')
        if hh in constraints:
            if abs(constraints[hh]-target) > 1e-10:
                raise ValueError(f'water H-H target differs: {residue}')
        else:
            system.addConstraint(a, b, target*unit.nanometer)
            constraints[hh] = target
            added += 1
        waters += 1
        expected_hh.append((a, b, target))
    if waters == 0:
        raise ValueError('no three-site waters found')
    return {'waters': waters, 'added_hh_constraints': added,
            'total_constraints': system.getNumConstraints()}, expected_hh
