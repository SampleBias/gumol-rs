# Approved-plan diagnostic results, 2026-11-06

These checks use `e50c6b6f0dbbe34007baabffcff77e9018887a36` plus the
working-tree analysis changes. They do not close the production gates.

## Forced SETTLE reference

`settle-reference.json` contains the output and hashes from the documented
synthetic reference rerun described in the
[gate ledger](../../../../../docs/FINAL_PUSH_GATE_LEDGER.md). The four-atom
initial-frame check does not validate constrained pressure coupling.

## GTX 1050 Ti CUDA compiler diagnostic

The host has compute capability 6.1. With its default CUDA 13.4 NVRTC,
six of seven pair-force tests failed because `compute_61` was rejected.
An isolated NVIDIA `nvidia-cuda-nvrtc-cu12==12.9.86` wheel was downloaded
and extracted under `/tmp/gumol-nvrtc12`. The wheel SHA-256 is
`210cf05005a447e29214e9ce50851e83fc5f4358df8b453155d5e1918094dcb4`;
`libnvrtc.so.12` SHA-256 is
`7c67c6b51ea0e0279634cebd676ff7efda1674806444520c84430ad5c35fe625`.
NVRTC reports version 12.9 and includes architecture 61 in its supported list.
The diagnostic toolkit directory symlinked its `include` to the existing
`/opt/cuda/include`, and `lib64` to the extracted wheel library directory;
an unversioned `libnvrtc.so` link selected the wheel's version 12 library.
No system CUDA installation was changed. `ldd` confirmed the pair fixture
linked to the extracted `libnvrtc.so.12` and system `libcuda.so.1`.

The following was run with GPU access outside the sandbox:

```sh
CUDA_PATH=/tmp/gumol-nvrtc12/toolkit \
LD_LIBRARY_PATH=/tmp/gumol-nvrtc12/toolkit/lib64 \
CARGO_TARGET_DIR=/tmp/gumol-nvrtc12/target \
GUMOL_REQUIRE_GPU=1 \
cargo test -p gumol --features gpu,pme --test gpu-lj-agreement --test gpu-coulomb-agreement --release
```

All seven pair and seven Coulomb tests passed, none ignored. Certain fixtures
deliberately exercise CPU fallback; these results do not validate a complete
protein, membrane or study configuration. The temporary setup may be removed
by the host and must be recreated and checked before reuse. The diagnostic
mixes the host CUDA headers with a separate runtime compiler and is not a
frozen or independently validated production environment. Confirm actual
device execution, agreement, capacity and throughput for each selected study
configuration before choosing GPU production.
