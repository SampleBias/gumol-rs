#!/usr/bin/env python3
"""Extract sparse full-precision frames from the existing 2 fs SETTLE run.

The output is a small test fixture; trajectories and engine binaries stay
outside the repository. This is not an equilibrated or production system.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from validate_settle_lj_reference import BOX, CONSTRAINTS, MASSES


ROOT = Path(__file__).parent
PROTOCOL = ROOT / "gates/20261105/dispersion/SETTLE_TWOFS_PROTOCOL.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path, help="2fs subdirectory created by explore_settle_lj_timesteps.py")
    parser.add_argument("--summary", type=Path, required=True, help="summary from the same parent run")
    parser.add_argument("--output", type=Path, required=True, help="new JSON file; must not exist")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    summary = json.loads(args.summary.read_text())
    matched = [r for r in summary["results"] if r["dt_fs"] == 2.0 and r["duration_ps"] == 0.2]
    if len(matched) != 1 or matched[0]["frames"] != 101:
        raise ValueError("expected the 101-frame, 0.2 ps reference run")
    files = [args.run_dir / name for name in ("pos.xvg", "vel.xvg", "run.tpr", "run.trr", "run.log")]
    pos, vel = (np.loadtxt(path) for path in files[:2])
    expected_times = np.arange(101) * 0.002
    if (pos.shape != (101, 13) or vel.shape != pos.shape
            or not np.allclose(pos[:, 0], expected_times, rtol=0, atol=1e-10)
            or not np.allclose(vel[:, 0], expected_times, rtol=0, atol=1e-10)
            or not np.isfinite(pos).all() or not np.isfinite(vel).all()):
        raise ValueError("missing, nonfinite or misaligned full-precision trajectory frames")
    frames = [{"step": index, "time_ps": float(pos[index, 0]),
               "positions_nm": pos[index, 1:].reshape((4, 3)).tolist(),
               "velocities_nm_ps": vel[index, 1:].reshape((4, 3)).tolist()}
              for index in range(0, 101, 10)]
    record = {"scope": "Sparse synthetic forced-SETTLE 2 fs reference; not production validation",
              "dt_fs": 2.0, "duration_ps": 0.2, "masses_u": MASSES,
              "box_nm": BOX.tolist(), "constraints": CONSTRAINTS,
              "source_inputs_sha256": summary["inputs_sha256"],
              "gromacs_actual_binary_sha256": summary["gromacs_actual_binary_sha256"],
              "source_files_sha256": {p.name: sha(p) for p in files},
              "trajectory_summary_sha256": sha(args.summary), "comparison_protocol_sha256": sha(PROTOCOL),
              "frames": frames}
    with args.output.open("x") as handle:
        json.dump(record, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"scope": record["scope"], "frames": len(frames), "dt_fs": record["dt_fs"],
                      "duration_ps": record["duration_ps"]}, indent=2))


if __name__ == "__main__":
    main()
