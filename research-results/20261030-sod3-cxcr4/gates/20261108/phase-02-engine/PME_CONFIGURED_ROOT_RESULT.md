# Repository Amber PME order override: targeted checks

**Result: an explicit PME order is available, but Phase 2 remains open.** The
repository implementation failed the first related-POPC comparison at its
default requested Ewald accuracy and passed a separately specified tighter
follow-up. These are static engineering checks on three related cropped
states, not independent force-field, membrane or production validation.

The Amber TOML input now accepts `amber_pme_order` as an even integer from 2
through 8 when `amber_coulomb = "pme"`; omitting it retains order 4. The Rust
API provides `read_amber_with_pme_order` without changing the `AmberOptions`
struct. The version-1 verified Amber recipe is unchanged, and controlled
diagnostics reject the unrecorded field. Input tests exercise the explicit
order, existing default, pair scales, invalid values and the TOML route. The
CLI check verifies single-object JSON and that validation preserves an
existing output file, and checks that the unsupported controlled capture
does not publish a capture.

## Repository solver versus OpenMM

The [initial protocol](PME_CONFIGURED_ROOT_POPC_PROTOCOL.md) tested actual
repository PME at order 6, 0.5 Å target spacing, 10 Å cutoff and requested
accuracy `1e-5`. All three cases failed energy and force limits against the
retained OpenMM Reference result. Between 15,751 and 15,800 of 24,819 force
components exceeded their limits; the maximum error was `3.55 kJ/mol/nm`.
Energy errors were `1.06–2.02 kJ/mol`, against limits of about `1.00 kJ/mol`.
The selected alpha was `0.251121 Å⁻¹`. See the [complete original result](pme-configured-root-popc.json).

In the separately specified [tighter follow-up](PME_CONFIGURED_ROOT_TIGHT_PROTOCOL.md),
the same three inputs passed all energy and force limits at requested
accuracies `1e-9` and `1e-10`. The selected alphas were `0.393910` and
`0.422127 Å⁻¹`, respectively. Across the three snapshots, maximum force
errors were at most `0.00312 kJ/mol/nm` at `1e-9` and `0.00542 kJ/mol/nm`
at `1e-10`. The tighter requested value thus did not monotonically reduce
the force error at this fixed mesh. The [follow-up result](pme-configured-root-tight.json)
records the numerical values and resource observations. It does **not**
reverse the original failure or establish a production setting.

Each calculation used one CPU thread and completed under the prospective
90-second and 2 GiB address-space caps. These snapshots share one cropped
preparation and the same Amber input with the reference; the comparisons do
not establish independent conversion, full virial, constrained pressure,
membrane sampling, GPU execution or study-scale resource requirements. The
baseline outputs, executable and source snapshot are retained under
Git-ignored `dev_archive/generated/pme-configured-root-popc-20261108/`; the
follow-up outputs are in `dev_archive/generated/pme-configured-root-tight-20261108/`.
JSON hashes pin the original paths, but do not authenticate those files.
The original benchmark source snapshot predates a later non-Amber input guard
and option-validation refactor. A [post-refactor reproduction](pme-configured-root-refactor.json)
on one snapshot matched both earlier runs within `3.90e-13 kJ/mol/nm` per
force component and reproduced the `1e-5` failure and `1e-9` pass. The
result pins the rebuilt binary and sources; those and the reproduced outputs
are retained under Git-ignored
`dev_archive/generated/pme-configured-root-refactor-20261108/`.

The repository's device-required order-6 PME test passed on an NVIDIA GTX
1650 with driver 615.78.08. It compared CPU and device-combined energy, all
force and virial components, and verified a device Coulomb call on a synthetic
scaled four-atom fragment. The PME reciprocal mesh remains on the CPU. This
is a device/interface check, not an independent reference or validation of
the three POPC states on the GPU. The command was:

```text
GUMOL_REQUIRE_GPU=1 RAYON_NUM_THREADS=1 cargo test --offline --release -p gumol --features gpu,pme --test gpu-coulomb-agreement pme_order_six_scaled_fragment_matches_cpu_on_device -- --nocapture
```

The test reported one pass, no failures or skips. Its source SHA-256 is
`94c88ff5c477d2528a2550a238fde1ec454c33320442c9c03b1b856a7bde8728`;
the retained test executable is
`cf336e5b0fe7bcadf116a0ccb6fc454d517cccf1a4c377f8f88c8b388d156e51`.

## Input and CLI verification

The `gumol-input` tests passed with and without the PME feature. The targeted
PME CLI test verifies JSON output, preservation of an existing output file,
invalid-order rejection, and that controlled capture rejects the unrecorded
order field before publishing a capture. An initial version of the last check
failed for an unrelated absolute output-path rule; its fixture was corrected
and the test now asserts the specific unsupported-field error. The targeted
test then passed.

An initial full debug CLI run was interrupted after several failures while
overlapping feature builds; it did not produce complete failure diagnostics.
The first release run finished with 55 passes and three dose-related failures:
the linked library looked for `tables.lock.toml` under an old temporary
research-source path. A fresh release build in an isolated target directory
passed all 58 CLI tests, including the three previously failing tests. This
establishes the clean-build result; it does not turn the interrupted debug run
into a pass. Formatting and input-crate Clippy checks passed with existing
toolchain and repository warnings.

Next, compare the actual configured repository path on independent
preparations and additional force fields, geometries and charge states;
resolve the known background convention, evaluate virials and device paths,
and complete pressure and membrane validation before selecting a backend.
