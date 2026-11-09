# Experimental Amber PME import: static development results

**Result: the targeted special-pair, related POPC and device-interface
checks passed.** The tests use an isolated research source copy with a
sixth-order Amber PME import, the prior revised Ewald parameter selection and
the experimental uniform-background term. Those changes are **not integrated
into the production engine**, and Phase 2 and membrane validation remain open.

## Imported exclusions and 1–4 scales

The [prospective protocol](PME_AMBER_SPECIAL_PAIRS_PROTOCOL.md) reused the
neutral six-particle Amber fixture with four configurations and two SCEE
values. For all eight cases, every force component and six energy changes
passed the prescribed bounds against both the retained pinned GROMACS results
and a separately constructed OpenMM Reference direct-Ewald system. All 24
diagonal virial components passed against independently evaluated OpenMM
finite-strain energies. The largest force-component errors were `6.47e-4`
against OpenMM and `6.81e-4 kJ/mol/nm` against GROMACS; the largest diagonal
virial error was `1.92e-4 kJ/mol`. The largest energy-change errors were
`1.38e-5 kJ/mol` against either reference. OpenMM energy convergence and the
two strain steps met their prospective limits.

The intentionally incorrect SCEE and missing 1–5 exclusion controls produced
12 and six failing force components, respectively. The [machine-readable
result](pme-amber-special-pairs.json) records the input and binary hashes,
reference construction, values and controls. The GROMACS data are retained
from an earlier pinned run; OpenMM was independently configured from the
declared pair list, not from the Amber topology. These checks do not cover
all topologies or force-field components.

## Related POPC static states

The [bounded POPC protocol](PME_AMBER_POPC_REFERENCE_PROTOCOL.md) compared the
same candidate with the retained OpenMM Reference results for three related
8,273-atom POPC/water snapshots. All energies and all force components passed
the stated engineering limits; the largest component error was `0.00355
kJ/mol/nm` and the largest absolute energy error was `0.0401 kJ/mol`. The
reference convergence checks also passed. The [result](pme-amber-popc-reference.json)
records each case, including force RMS, resources, input and output hashes.

Single-thread diagnostic wall times were 6.42–7.27 seconds and per-process
Linux `wait4` peak RSS was 207.8–208.0 MiB on this host. These include the
example's energy, force and virial calculations and are not controlled
benchmarks or production capacity measurements. The input states are small
perturbations of one cropped preparation with artificial seams, and both
engines use the same Amber input. The check does not validate independent
force-field conversion, full virial, membrane sampling or pressure coupling.

An additional [cutoff-crossing audit](popc-strain-cutoff-audit.json) found
187, 191 and 230 ordinary active pairs crossing 10 Å under `±5e-5` affine
strains along x, y and z, respectively. At `±1e-4`, the counts were 382, 391
and 419. The all-particle exploratory `5e-5` count preceded the audit; the
interaction classification and larger step were follow-up checks. The
closest pair was about `9.87e-7 Å` from the cutoff. A separate scalar
crossing predicate agreed on 162 near-cutoff controls. These crossings mean
an uncorrected central energy difference may include cutoff jumps; they do
not quantify those jumps or determine the virial error. A meaningful POPC
virial reference must account for cutoff crossings or use a suitable
alternative formulation and fixture.

## Required-device interface

On an NVIDIA GeForce GTX 1650 with driver 615.78.08, the
[device-required test](PME_AMBER_GPU_SPECIAL_PAIRS_PROTOCOL.md) passed for
five Amber-imported systems: the two SCEE values, two deliberately incorrect
topologies and a net +0.5 e case. Every device-combined energy, force and
virial component matched the CPU Coulomb result under the test's limits, and
both wrong-topology controls changed the CPU forces. The test requires a
device result; PME reciprocal mesh work is still on the CPU. This is an
interface comparison, not an independent GPU physics reference or a
production benchmark. The [fixture manifest](pme-amber-gpu-fixtures.json)
pins the generated topologies and test source; all listed output hashes were
rechecked after execution. The command, from the isolated candidate tree, was:

```text
cargo test --offline --release -p gumol --features gpu,pme --test pme_amber_gpu_pairs_test --target-dir /tmp/gumol-phase2-pme-amber-order6-target -- --nocapture
```

It reported one passed test, zero failed, zero ignored. The test executable's
SHA-256 is `420933329b69d52ecc7fa95ff3be631e96642479da2a093bf390a784cf6fd4ac`;
the CPU diagnostic's is `a4b3ca0d2f7557415463f9e0dc6ed779e5b86d0870c409cea27eb5b170042172`.
Exact sources, generated fixtures and binaries are retained under Git-ignored
`dev_archive/generated/pme-amber-import-20261108/`, and POPC outputs under
`dev_archive/generated/pme-amber-order6-popc-20261108/`. The JSON files retain
their original `/tmp` paths and hashes; relocating or rebuilding those files
is needed for reproduction. Hashes do not authenticate origin. Four comparator
helper tests passed, including incomplete/non-finite output and discrepancy
controls.

The earlier order-4 PME failure is unchanged. The higher-order candidate
still needs independent larger preparations, full virial and strain checks,
additional force-field terms and cell shapes, mesh/resource scaling, and
validated pressure and ensemble behavior before any production integration.
No existing scientific default or acceptance gate was changed.
