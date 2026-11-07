# Phase 4 — Certified dosimetry

**Status:** implemented. `gumol dose compute` and `gumol dose compare` read the pinned NIST PSTAR water table. The legacy preset estimator is unchanged. Heavier-ion tables and signature checks are not part of this phase.

**Depends on:** the phase 1 CLI dispatcher for the `dose` subcommand. The
dose integral itself does not need a protein structure. Track LET helpers in
`gumol-sim/src/radiation/track.rs` and the exploratory estimator in
`environment.rs` stay in place.

**Unblocks:** an agent-readable absorbed dose whose inputs are named and
hashed, and a fluence that phase 5 can scale ionization counts against.

## Outcome

An agent can compute an absorbed dose rate from a pinned stopping-power table
and a spectrum, and can see whether that result is reference-checked.

```bash
gumol dose compute \
  --spectrum data/advanced/dose/monoenergetic_proton.toml \
  --material water \
  --output-format json
```

The existing presets (`mars_surface`, `deep_space_gcr`, `leo_trapped`,
`solar_maximum`) and `estimated_dose_rate_gy_per_day` stay on the exploratory
path documented in `doc/VALIDATION.md`. This phase adds a second calculator.
It does not rewrite the first.

## What "certified" means here

The report's `assurance` field is one of:

| Value | When it is used |
|-------|-----------------|
| `reference-checked` | The run used a built-in table set whose sha256 matches `tables.lock.toml`, and the comparison suite for that lock was the suite shipped with this version |
| `user-table` | The caller passed `--table` or a spectrum outside the locked set |
| `exploratory` | The caller asked for the legacy estimator on purpose (`--estimator exploratory`) |

There is no `certified: true` flag. A regulator, a space agency, or a
clinical authority certifies a calculation by reviewing this report outside
the binary. The CLI can record an optional attestation the user already has:

| Flag | Meaning |
|------|---------|
| `--attestation FILE` | Copy the file's sha256 and path into the report. The binary does not decide that the signature is valid |

Signature verification can be added in a later revision. This phase stores
the hash so an agent can compare two reports.

## Physical model

Absorbed dose rate in a thin target of the stated material:

\[
\dot D = \int \Phi(E)\,\frac{S(E)}{\rho}\,dE
\]

\(\Phi\) is the differential fluence rate (particles / cm² / s / MeV).
\(S/\rho\) is the mass stopping power (MeV cm² / g), linearly interpolated
in \(\ln E\) between table nodes. \(\dot D\) is converted to Gy/s and also
reported per day. Density is an input and defaults to 1.0 g/cm³ for water.
The integral uses log-spaced quadrature. The default point count is 200.
`--quadrature N` overrides it. N below 20 is exit 3.

The legacy estimator integrates flux times a Bethe–Bloch-style LET with a
20-point grid and the water conversion factor in
`SpaceRadiationEnvironment::compute_dose_rate`. Keep that function. The new
function is `reference_dose_rate` in the advanced module and reads tables
instead of the analytic LET proxy.

Equivalent dose is off unless `--equivalent` is set. When it is set, each
energy bin is multiplied by the ICRP Publication 60 quality factor \(Q(L)\),
which Publication 103 retained for operational quantities. This is \(Q(L)\),
not the radiation weighting factor \(w_R\). \(L\) is in keV/µm:

| LET | \(Q(L)\) |
|-----|----------|
| \(L < 10\) | 1 |
| \(10 \le L \le 100\) | \(0.32 L - 2.2\) |
| \(L > 100\) | \(300 / \sqrt{L}\) |

\(L\) for this factor comes from the same stopping-power table converted to
keV/µm with the material density, so the quality factor and the absorbed
dose share one data source. The report names both `absorbed_dose_rate_gy_per_day`
and, only when requested, `equivalent_dose_rate_sv_per_day`.

## Tables

```
data/advanced/dose/
  tables.lock.toml
  pstar_proton_water.txt
  spectra/monoenergetic_proton.toml
```

`tables.lock.toml` lists each file, a version string, a citation, and a
sha256. The loader hashes the bytes and exits 4 on a mismatch with a
built-in id. A user `--table` is hashed, stored, and marked `user-table`.
It does not have to match the lock.

Ship one public-domain table: protons in liquid water, trimmed to the energy
window the file header states, with the NIST PSTAR citation in that header.
Do not scrape NIST at runtime. Adding ASTAR, heavier ions, or another
material is a new row in the lock and a new comparison fixture, done in a
follow-up change that bumps `table_set_version`.

Spectrum TOML:

```toml
particle = "proton"          # proton, alpha, electron
energy_unit = "MeV"
fluence_unit = "per_cm2_s_MeV"

[power_law]
amplitude = 1.0
spectral_index = 2.5
e_min = 1.0
e_max = 100.0

# or, instead of [power_law]:
# [[points]]
# energy = 10.0
# fluence = 1.0
```

A monoenergetic check spectrum is a single point with a narrow width stated
in the file (`width_mev`). The integral of a flat fluence across one table
bin must be reproducible by hand. That hand value is the first comparison
fixture.

## Module layout

```
gumol-sim/src/radiation/advanced/dosimetry.rs
data/advanced/dose/**
gumol-input   # optional [dosimetry] block, opt-in
src/main.rs   # `gumol dose`
tests/agent-cli.rs
doc/VALIDATION.md   # one paragraph pointing at assurance levels
```

`[dosimetry]` on a simulation input does not replace `[radiation]`. When both
are present, the pre-run log prints the exploratory line as it does now and
an additional reference-checked line. The simulation JSON gains a
`dosimetry` object only when the block is present. The first phase that adds
fields to the simulation result (this phase or phase 3) bumps that object to
schema 3. The later phase adds its fields under schema 3. Do not invent a
schema 2.1. Document which fields are present.

## CLI

### `gumol dose compute`

| Flag | Required | Meaning |
|------|----------|---------|
| `--spectrum FILE` | yes | Spectrum TOML |
| `--material water` | yes | Selects the locked table. Only `water` in this phase |
| `--table FILE` | no | Replace the locked stopping-power table |
| `--quadrature N` | no | Log-spaced points, default 200 |
| `--equivalent` | no | Include \(Q(L)\) |
| `--estimator exploratory` | no | Call the legacy estimator and label it |
| `--attestation FILE` | no | Record a hash |
| `--output FILE` | no | Write `.dose.json` |
| `--validate` | no | Parse spectrum and lock. Write nothing. Do not require the integral |

```json
{
  "schema_version": 1,
  "family": "advanced-radiation",
  "status": "ok",
  "operation": "dose-compute",
  "assurance": "reference-checked",
  "table_set_version": "2026.1",
  "table_sha256": "...",
  "particle": "proton",
  "material": "water",
  "density_g_per_cm3": 1.0,
  "quadrature_points": 200,
  "absorbed_dose_rate_gy_per_s": 0.0,
  "absorbed_dose_rate_gy_per_day": 0.0,
  "equivalent_dose_rate_sv_per_day": null,
  "elapsed_ms": 5
}
```

`--validate` returns null dose fields and `assurance` based on which table
would be used. A lock mismatch is exit 4 even under `--validate`, because the
built-in table set is part of the installation, not a user output.

### `gumol dose compare`

Runs the shipped comparison fixtures and writes one JSON object with
`operation: "dose-compare"`, `failures`, and `max_relative_error`. Exit 4 if
any fixture exceeds its tolerance. Tolerances live in the fixture file, not
in this prose, and are set when the table is imported. The first fixture is
the hand-integrated monoenergetic proton. A second fixture may compare a
published dose rate. Cite the source next to the expected value. If a
published number is not imported in the first implementation pass, `compare`
still runs the hand fixture and the phase can close.

## Report contents

`.dose.json` is the stdout object plus:

| Field | Purpose |
|-------|---------|
| `spectrum_sha256` | Bytes of the spectrum file |
| `integral_relative_remainder` | Difference between N and 2N quadrature, relative |
| `citations` | Strings from the lock file |
| `attestation_sha256` | Present only when `--attestation` was passed |

The quadrature remainder is reported and does not by itself fail the run.
The comparison fixture fails if the hand value is missed. Agents that need a
tighter integral raise `--quadrature`.

## Viz handoff

Dose is not a structure. gumol-viz does not draw this report. Agents read
`.dose.json`. A picture of the spectrum is out of scope for both
repositories in this phase. Track geometry for a single particle remains a
phase 5 `.track.json` overlay request. See
[viz-contract.md](../../../docs/advanced-radiation-parameters/viz-contract.md).

## Tests

| Test | Asserts |
|------|---------|
| Hand-integrated monoenergetic proton against the shipped table | Relative error under the fixture tolerance |
| Doubling quadrature | Remainder shrinks for the power-law fixture |
| Tampered table bytes with the locked id | Exit 4 |
| `--table` pointing at the same bytes | `assurance` is `user-table` even if the hash matches, because the id was not the built-in one |
| `--estimator exploratory` on a preset | Finite, non-negative, `assurance` is `exploratory`, and the value matches `estimated_dose_rate_gy_per_day` for that preset |
| `--equivalent` omitted | `equivalent_dose_rate_sv_per_day` is null |
| `--validate` with `--output` aimed at an existing file | Destination bytes unchanged |
| `[radiation]` simulation without `[dosimetry]` | Log line and behavior unchanged |

## Acceptance

- `gumol dose compute` and `gumol dose compare` match this contract.
- Built-in tables are hash-locked. The citation is in the data file.
- `doc/VALIDATION.md` gains a short section that points `reference-checked`
  at this command and leaves the preset dose rates on the exploratory list.
- The legacy function and its tests still pass.
- No network call is required to compute a dose.

## Held for later

Heavier-ion and electron tables, spacecraft shielding transport, a tissue
weighting factor \(w_T\), signature verification of `--attestation`, and any
wording in the JSON that would claim an external authority has approved the
binary.
