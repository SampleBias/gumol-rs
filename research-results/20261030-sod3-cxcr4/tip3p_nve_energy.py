"""Cutoff-shift energy helper for the TIP3P NVE engineering diagnostic."""
import numpy as np


def cutoff_shift(positions, box, pair_i, pair_j, cutoff_values, cutoff):
    """Subtract cutoff energy for ordinary pairs inside a periodic cutoff."""
    xyz = np.asarray(positions, dtype=float)
    lengths = np.asarray(box, dtype=float)
    if (xyz.ndim != 2 or xyz.shape[1] != 3 or lengths.shape != (3,) or
            not np.isfinite(xyz).all() or not np.isfinite(lengths).all() or
            np.min(lengths) <= 0 or not np.isfinite(cutoff) or cutoff <= 0):
        raise ValueError('invalid coordinates, cell or cutoff')
    if len(pair_i) != len(pair_j) or len(pair_i) != len(cutoff_values):
        raise ValueError('cutoff pair arrays have different lengths')
    delta = xyz[pair_i]-xyz[pair_j]
    delta -= lengths*np.rint(delta/lengths)
    inside = np.linalg.norm(delta, axis=1) < cutoff
    return -float(np.sum(np.asarray(cutoff_values)[inside]))
