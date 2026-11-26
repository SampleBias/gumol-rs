"""Check periodic cutoff-crossing enumeration against the exhaustive Phase 2 calculation."""
import json

import numpy as np
from check_pressure_frame import neighbors
from phase2_membrane_pressure import corrections


def check():
    rng = np.random.default_rng(20261126)
    strains = [1e-5, 5e-6]
    box = np.array([7., 8., 9.])
    # Straddling the cutoff on each axis also exercises a pair across the box face.
    centers = np.array([[6.7, 1., 1.], [.699997, 1., 1.], [2., 2., 2.], [2., 3.000002, 2.],
                        [4., 4., 4.], [4., 4., 5.000002]])
    centers = np.vstack([centers, rng.uniform(-box, 2*box, size=(140, 3))])
    q = np.repeat(centers, 2, axis=0)
    q[1::2] += rng.uniform(-.13, .13, size=centers.shape)
    centers = np.repeat((q[::2]+q[1::2])/2, 2, axis=0)
    params = np.tile([.3, .31, .2], (len(q), 1))
    exceptions = {(0, 2)}
    counts = []
    for offset in (np.zeros(3), np.array([.43, -.71, .62])*box):
        # Wrap whole molecules by their center, including cases with atoms across a face.
        shift = offset - box*np.floor((centers+offset)/box)
        whole, middle = q+shift, centers+shift
        full = corrections(whole, middle, box, params, exceptions, strains)
        selected = corrections(whole, middle, box, params, exceptions, strains, neighbors(whole, middle, box, strains))
        if selected != full or any(row["atoms"] == [0,2] for series in selected.values() for row in series):
            raise ValueError("bounded and exhaustive crossing lists differ")
        counts.append(sum(len(series) for series in full.values()))
    if not counts[0] or counts[0] != counts[1]:
        raise ValueError("periodic control did not preserve active crossings")
    return {"atoms":len(q), "strains":strains, "crossings_by_image":counts,
            "identical_pairs_endpoint_radii_and_energy_adjustments":True}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, allow_nan=False))
