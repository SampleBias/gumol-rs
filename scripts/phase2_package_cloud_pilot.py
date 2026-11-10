#!/usr/bin/env python3
"""Build the verified private bundle for the single 1 ps POPC pilot."""
from pathlib import Path
import json
import sys
import phase2_package_cloud_capacity as capacity

capacity.EXTRA += [
    Path("examples/phase2_membrane_pilot.rs"),
    Path("scripts/phase2_hf_membrane_pilot.sh"),
    Path("scripts/phase2_assess_membrane_pilot.py"),
    Path("scripts/phase2_package_cloud_pilot.py"),
]
capacity.main()
output = Path(sys.argv[sys.argv.index("--output") + 1])
manifest_path = output / "phase2-capacity-bundle-manifest.json"
manifest = json.loads(manifest_path.read_text())
manifest["scope"] = "Private source and prepared POPC inputs for one 1 ps fixed-cell GPU pilot."
manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
print(json.dumps({"pilot_bundle_manifest_sha256": capacity.sha(manifest_path)}))
