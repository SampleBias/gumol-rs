"""Check the serialized GFN2-fitted site parameters against OpenMM metal forces."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from audit_spring_feasibility import old_targets
from fit_metal_springs import KJ_PER_HARTREE, METALS, atom_parameters
from fit_sampled_site import SampledSite
from metal_cluster import BOHR_A, DATA
from probe_pbe_transfer import geometry
from sample_metal_forces import samples


def context(labels, parameters, terms):
    import openmm as mm

    system = mm.System()
    nonbonded = mm.NonbondedForce()
    bonds = mm.HarmonicBondForce()
    angles = mm.HarmonicAngleForce()
    bohr_nm = BOHR_A*.1
    for charge, sigma, epsilon in zip(*parameters, strict=True):
        system.addParticle(1.)
        nonbonded.addParticle(charge, sigma*bohr_nm, epsilon*KJ_PER_HARTREE)
    for bond in terms["distances"]:
        if bond["k_Eh_per_bohr2"]:
            a, b = [labels.index(label) for label in bond["atoms"]]
            bonds.addBond(a, b, bond["equilibrium_A"]*.1, bond["k_Eh_per_bohr2"]*KJ_PER_HARTREE/bohr_nm**2)
    for angle in terms["angles"]:
        if angle["k_Eh_per_rad2"]:
            a, b, c = [labels.index(label) for label in angle["atoms"]]
            angles.addAngle(a, b, c, angle["equilibrium_rad"], angle["k_Eh_per_rad2"]*KJ_PER_HARTREE)
    for force in (nonbonded, bonds, angles):
        system.addForce(force)
    return mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName("Reference"))


def evaluate(xml, frozen_path, packages=None):
    import openmm
    from openmm import unit

    frozen = json.loads(frozen_path.read_bytes())
    for path in (xml/"tip3p.xml", xml/"protein.ff14SB.xml", DATA/"environment/reduced-charges.json"):
        if sha(path.read_bytes()) != frozen["input_sha256"][path.name]:
            raise ValueError("inconsistent parameter source")
    result = {}
    for name, model in frozen["models"].items():
        site = SampledSite(xml, model["choice"])
        cases = [(n, labels, xyz) for n, labels, xyz, _ in old_targets()]
        for i, (_, xyz) in enumerate(samples(site.spring.model, site.spring.dry, False)):
            cases.append((f"perturbation_{i+1}", site.labels, xyz))
        for n in ("wet-control", "dry-zinc-displacement"):
            cluster, xyz, _ = geometry(n)
            cases.append((n, cluster.labels, xyz))
        if packages is not None:
            from audit_sequence_panel import PANEL
            from check_tetramer_metals import package_sites
            for construct in PANEL:
                _, centers = package_sites(packages/construct,site.spring.model)
                cases.extend((f"{construct}/{chain}",site.labels,xyz) for chain,xyz in centers.items())
        engines = {}
        errors = {}
        for label, labels, xyz in cases:
            key = tuple(labels)
            if key not in engines:
                params = atom_parameters(labels, site.spring.charges, xml)
                engines[key] = context(labels, params, model["terms"])
            engine = engines[key]
            engine.setPositions(xyz*.1)
            output = engine.getState(getForces=True).getForces(asNumpy=True)
            reference = output.value_in_unit(unit.kilojoule_per_mole/unit.nanometer)
            indices = [labels.index(m) for m in METALS]
            reference = reference[indices]*(.1*BOHR_A/KJ_PER_HARTREE)
            base, design = site.force_terms(labels, xyz, model["angles"])
            expected = (base+design @ model["coefficients"]).reshape(2, 3)
            errors[label] = np.linalg.norm(reference-expected, axis=1).tolist()
        result[name] = errors
    worst = max(max(v) for cases in result.values() for v in cases.values())
    if worst > 1.e-8:
        raise ValueError(f"serialized OpenMM site force discrepancy: {worst:.6g} hartree/bohr")
    return {"fit_sha256":sha(frozen_path.read_bytes()), "openmm":openmm.__version__, "platform":"Reference",
            "metal_order":METALS, "errors_Eh_per_bohr":result, "maximum_Eh_per_bohr":worst}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml", type=Path)
    parser.add_argument("frozen", type=Path)
    parser.add_argument("--packages", type=Path, help="include the 16 sites from the four Amber exports")
    args = parser.parse_args()
    print(json.dumps(evaluate(args.xml, args.frozen, args.packages), indent=2, allow_nan=False))
