#!/usr/bin/env python3
"""Map the relaxed side chains into the capped MCPB large model and measure the force response."""

import argparse
import json
from pathlib import Path

import numpy as np

from audit_sequence_panel import sha
from build_common_core import xyz
from check_control_environment import SITES
from metal_cluster import DATA, Z, prepare, read_geometry
from relax_metal_cluster import ElectronicModel

LARGE_SHA = "916410ccd2ab069dd76a5f9d034653e141e76d3cf9fb1eed5e14ff454fdc71af"
CAP_HYDROGENS = {"H1", "H2", "H3"}


def embed(cluster, relaxed):
    data = (DATA / "reduced-large.pdb").read_bytes()
    if sha(data) != LARGE_SHA:
        raise ValueError("large model source checksum mismatch")
    source = prepare("reduced")
    rows = data.decode("ascii").splitlines()
    large, elements, points, mapping = [], [], [], {}
    for row in rows:
        atom = row[12:16].strip()
        label = f"{int(row[22:26])}.{atom}"
        if cluster.unpaired and label == "113.HE2":
            continue
        large.append(label)
        elements.append(atom.title() if atom in {"CU", "ZN"} else atom[0])
        points.append(xyz(row))
    for i, label in enumerate(cluster.labels):
        residue, atom = label.split(".")
        if residue == "2128":
            j = len(large)
            large.append(label)
            elements.append(cluster.elements[i])
            points.append(relaxed[i])
        elif atom in CAP_HYDROGENS:
            continue
        else:
            target = label if atom != "CH3" else residue + ".CA"
            j = large.index(target)
            before = source.coords[source.labels.index(label)]
            if elements[j] != cluster.elements[i] or not np.array_equal(points[j], before):
                raise ValueError(f"identity or original coordinates differ for {target}")
            points[j] = relaxed[i]
        mapping[label] = large[j]
    electrons = sum(Z[e] for e in elements) - 2
    if (len(large) != len(set(large)) or len(mapping) != len(cluster.labels)-21
            or electrons != 858-cluster.unpaired+10*cluster.water):
        raise ValueError("large model composition or cap mapping mismatch")
    return large, elements, np.array(points), mapping


def populations(labels, elements, coords, unpaired):
    calculator = ElectronicModel(elements, coords, 2, unpaired).calculator
    calculator.set("save-integrals", 1)
    result = calculator.singlepoint()
    q = np.array(result.get("charges"))
    grad = np.array(result.get("gradient"))
    density, overlap = result.get("density-matrix"), result.get("overlap-matrix")
    if density.ndim == 3 and density.shape[0] == 2:
        ao_atoms = calculator.get("shell-map")[calculator.get("orbital-map")]
        ao_spin = np.einsum("ij,ji->i", density[0] - density[1], overlap)
        spin = np.bincount(ao_atoms, weights=ao_spin, minlength=len(labels))
    elif density.ndim == 2 and unpaired == 0:
        spin = np.zeros(len(labels))
    else:
        raise ValueError("unexpected electronic spin channels")
    if (q.shape != (len(labels),) or grad.shape != coords.shape
            or not np.isfinite(grad).all() or not np.isfinite(q).all() or not np.isfinite(spin).all()
            or abs(q.sum()-2) > 1.e-6 or abs(spin.sum()-unpaired) > 1.e-6):
        raise ValueError("invalid electronic populations or gradients")
    residues = sorted({label.split(".")[0] for label in labels}, key=int)
    by_residue = {r: float(sum(s for k,s in zip(labels, spin) if k.split(".")[0] == r)) for r in residues}
    return q, grad, by_residue


def evaluate(path):
    cluster, relaxed, digest = read_geometry(path)
    large, elements, coords, mapping = embed(cluster, relaxed)
    q, grad, large_spin = populations(large, elements, coords, cluster.unpaired)
    _, small_grad, small_spin = populations(cluster.labels, cluster.elements, relaxed, cluster.unpaired)
    differences = {name: float(np.linalg.norm(grad[large.index(name)] - small_grad[cluster.labels.index(name)]))
                   for name in SITES}
    # Compare distances across the boundary, skipping covalently connected anchor atoms.
    moved = [large.index(mapping[name]) for name, free in zip(cluster.labels, cluster.movable)
             if free and name in mapping]
    retained = [i for i, name in enumerate(large) if name not in mapping.values()]
    sep = np.linalg.norm(coords[moved, None] - coords[retained][None, :], axis=-1)
    j, k = np.unravel_index(sep.argmin(), sep.shape)
    return {"small_record_sha256": digest, "large_input_sha256": LARGE_SHA,
            "state": cluster.state, "water": cluster.water, "start": cluster.start,
            "charge": 2, "unpaired": cluster.unpaired, "electrons": sum(Z[e] for e in elements)-2,
            "small_to_large_labels": mapping, "large_labels": large,
            "GFN2-xTB_atomic_populations_net_charges_e": q.tolist(),
            "shortest_free_to_backbone_contact": {"atoms": [large[moved[j]], large[retained[k]]],
                                                 "distance_A": float(sep[j,k])},
            "large_minus_small_force_norms_Eh_per_bohr": differences,
            "large_Mulliken_spin_by_residue": large_spin, "small_Mulliken_spin_by_residue": small_spin,
            "small_site_forces_Eh_per_bohr": {name: (-small_grad[cluster.labels.index(name)]).tolist() for name in SITES},
            "large_site_forces_Eh_per_bohr": {name: (-grad[large.index(name)]).tolist() for name in SITES}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("relaxation", type=Path)
    print(json.dumps(evaluate(parser.parse_args().relaxation), indent=2, allow_nan=False))
