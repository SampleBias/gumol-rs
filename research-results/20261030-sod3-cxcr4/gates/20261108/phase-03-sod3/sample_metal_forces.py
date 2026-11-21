"""Generate reproducible dry, perturbed first-shell configurations and GFN2 metal forces."""

from importlib.metadata import version
import json

import numpy as np

from audit_sequence_panel import sha
from fit_metal_springs import METALS
from metal_cluster import BOHR_A, DATA, read_geometry
from relax_metal_cluster import ElectronicModel


def samples(model, relaxed, training):
    rng = np.random.default_rng(13961 if training else 77319)
    fractions = (0., .25, .5, .75) if training else (.2, .6)
    groups = np.array([label.split(".")[0] for label in model.labels])
    for fraction in fractions:
        center = (1-fraction)*relaxed + fraction*model.coords
        if training:
            yield fraction, center
        for _ in range(8 if training else 3):
            trial = center.copy()
            for group in dict.fromkeys(groups):
                width = .025 if group in ("225", "226") else .035
                trial[groups == group] += rng.normal(0., width, 3)
            yield fraction, trial


def sample_key(xyz):
    return sha(np.asarray(xyz).round(10).astype("<f8").tobytes())


def evaluate():
    model, dry, digest = read_geometry(DATA/"results/reduced-dry-crystal.json")
    result = {"geometry_sha256":digest, "tblite":version("tblite"), "numpy":np.__version__,
              "metal_order":METALS, "charge":2, "unpaired":0}
    indices = [model.labels.index(m) for m in METALS]
    for key in ("training", "holdout"):
        records = []
        for fraction, xyz in samples(model, dry, key=="training"):
            electronic = ElectronicModel(model.elements, xyz, 2, 0)
            _, gradient = electronic.evaluate(xyz/BOHR_A)
            records.append({"fraction":fraction, "coords_sha256":sample_key(xyz),
                            "force_Eh_per_bohr":(-gradient[indices]).tolist()})
        result[key] = records
    return result


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2, allow_nan=False))
