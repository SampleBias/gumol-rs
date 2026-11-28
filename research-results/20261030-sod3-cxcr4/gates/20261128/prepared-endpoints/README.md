# E343K inputs for a frozen-endpoint force comparison

**Both conditioned CXCR4 E343K preparations passed the local native input check.** A comparison of E343K forces with a converged double-precision reference is still outstanding. These checks used local CPU resources. [Machine-readable input checks and remaining measurements](e343k-readiness.json)

| Preparation | Atoms read from Amber | Hydrogen-bond constraints reconstructed | Negative control |
| --- | ---: | ---: | --- |
| 41001 | 266,968 | 235,152 | Rejected coordinates from 41002 |
| 41002 | 266,968 | 235,152 | Rejected coordinates from 41001 |

The two preparations share a topology but have distinct conditioned coordinates. The native reader checked both file digests and reconstructed the atom and constraint counts against each pinned Phase 4 startup record. Both coordinate swaps failed before a success record was written. The reference inputs have 266,965 atoms and 235,151 constraints. The reader obtains the inventory from the selected record. [Phase 4 preparation evidence](../../20261122/phase-04-cxcr4/PANEL_CONDITIONING.md) · [Native reader](../../../../../examples/study_endpoint_forces.rs)

## Reproduce the E343K check

From the repository root, use a new working directory on a filesystem with room for both unpacked Amber topologies. The script verifies the Phase 4 evidence, extracts the inputs, and runs the positive and swapped-coordinate cases.

```sh
cargo build --release --locked -p gumol --features pme --example study_endpoint_forces
gate=research-results/20261030-sod3-cxcr4/gates/20261128/prepared-endpoints
python3 -B "$gate/check_e343k.py" target/release/examples/study_endpoint_forces "$new_work_dir"
```

For a single preparation, pass the independently recorded SHA-256 of its successful startup JSON. The directory contains `system.prmtop` and the conditioned `system.inpcrd`. The output directory must be new.

```sh
worker=target/release/examples/study_endpoint_forces
"$worker" verify-start "$directory" "$startup_json" "$startup_sha256" "$output"
```

## Reference replay and next variant measurements

Local replay of the two original reference 41001 endpoints reproduced the complete archived comparison JSON byte for byte, SHA-256 `d347718160d634f4191179de991709eed0106c236eb2354c6c1e6b69409c3b73`. Each of the four archived native reads had zero components outside tolerance out of 800,895. Both reads met all six relative-energy bounds. The revised native reader also restored the two original checkpoint geometries locally. The measured device forces in this replay were produced by the archived executable. [Historical measurements, inputs and replay command](../native-cxcr4/README.md)

To measure a variant, first obtain the variant's own pinned, completed pressure/restart checkpoints at the two intended temperatures. Choose and record the checkpoints before inspecting force differences. The restart record must identify the same preparation as the startup record. For each arm, use the archived protocol's `prepare` command with the selected records. This creates a frame bound to the preparation digest, checkpoint, periodic cell and restored coordinates.

```sh
gate=research-results/20261030-sod3-cxcr4/gates/20261128/native-cxcr4
python3 -B "$gate/endpoint_reference.py" prepare "$work" "$arm" --backup "$backup" \
    --preparation "$startup_json" --preparation-sha256 "$startup_sha256" \
    --restart-record "$restart_json" --restart-sha256 "$restart_sha256"
"$worker" verify "$segment" "$work/$arm/input.json" "$verify_output" "$startup_json" "$startup_sha256"
```

The proposed scientific comparison still requires the two prescribed CPU PME meshes, two strict-device native force reads per endpoint and the common-origin relative energies. Device measurement uses the same endpoint arguments with `measure` and a worker built with `pme,gpu-coulomb-neighbors`. Pass the same preparation and restart options to `compare_endpoints.py` when recounting the returned arrays. Existing reference calls without these options use the archived reference 41001 identity. The current protocol covers the orthorhombic Amber study settings and the two named temperature arms. Membrane equilibration is evaluated separately. [Prespecified tolerances](../../../../../docs/study-readiness/cxcr4-qualification-proposal-v1.md)
