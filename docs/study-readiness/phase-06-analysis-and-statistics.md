# Phase 6 — Analysis, statistics and candidate comparison

**Local Phase 6 development closed on 24 November 2026. Scientific acceptance remains open.** The fixed-cell reader, mapped secondary endpoints, screen ingestion, sampling diagnostics, comparative report and figure were exercised on local engineering and synthetic inputs. [Phase index](README.md)

The primary reader carried the first frame across a checkpoint boundary at both E343D temperature targets. A separate TRR decoder and NumPy fit checked all four engineering frames. Ordered atom identities were checked for eight CXCR4 starts and all four static SOD3 constructs. A synthetic 80-replica screen exercised the approved inference and selection rules. [Protocol](phase-06-primary-protocol-v1.md) · [Measurements and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/README.md)

The SOD3 reader images the A–D and B–C covalent dimers together and fits all four chains. All four original solvent-relaxed packages failed the 2.5 Å bond guard. In every package the Cys107–Cys189 disulfide measures 2.604 Å on chain B and 2.513 Å on chain C. Separate synthetic controls passed on all four full-size topologies. [Fixed-cell imaging protocol](phase-06-sod3-imaging-v1.md) · [Synthetic control specification](phase-06-sod3-synthetic-control-v1.md) · [Original failures and per-frame comparisons](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/sod3-imaging-reference.json)

## Development checklist

- [x] Specify the primary and secondary observables, units, reference frame, construct-specific numbering, missing regions, atom identities and weighting. Resolve the secondary sites on eight CXCR4 starts and four SOD3 topologies. [Secondary protocol](phase-06-secondary-protocol-v1.md) · [Mappings and measurements](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/secondary-reference.json)
- [x] Define and implement fixed-cell core and assembly imaging, partner and metal distances, explicit donor–hydrogen–acceptor geometry, and periodic site area including all explicit occluders. The per-site measurements and all four core chains retain their labels.
- [x] Implement the versioned screen adapter with model, equilibration, segment, random-stream and output provenance. Exercise two full-size segments on the complete 2,000-frame schedule. [Input and reporting contract](phase-06-input-and-reporting.md) · [Screen rehearsal](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/screen-rehearsal.json)
- [x] Compare all selected secondary values with alternate numerical calculations at preset tolerances. Exercise periodic overlap, numerical precision, rigid fitting, source rejection, cutoff boundaries and failure handling. Independent validation on qualified trajectories remains an acceptance item.
- [x] Define equilibration exclusions, windows, five blocks, autocorrelation, effective frame count, between-block change and the sampling review. The replica is the unit of inference.
- [x] Prespecify contrasts, effects, pointwise uncertainty intervals, small-sample limitations, multiplicity, failures and stopping criteria.
- [x] Implement the approved within-family primary-only ranking, thresholds, control and comparator handling, tie rule and bootstrap sensitivity. Structural comparisons require separate functional evidence.
- [x] Check all four generated contrast rows and their figure values against archived examples. Check the measured-rehearsal report against known block means and preserve failed, missing and unqualified replicas. [Reporting check](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/reporting-reference.json)
- [x] Record the primary and secondary choices before comparative production outcomes. The prospective protocols and earlier evidence are retained separately.

## Acceptance gate

- [x] Record the analysis, sampling, uncertainty, missing-data and ranking rules before comparing production candidates.
- [ ] Independently review the chemical and structural selections, cell policy, reference cases, numerical accuracy, report and statistics on qualified representative trajectories at final project QC.
- [ ] Qualify actual inputs and demonstrate equilibration, stationarity, replica independence and adequate sampling for the intended comparisons. The four original SOD3 starts exceed the covalent bound and still require metal-model qualification. CXCR4 study-temperature and pressure qualification remain open.

**Disposition.** All local development checks use CPU engineering traces or synthetic controls. They supply zero qualified screen replicas. Independent application validation is deferred to final project QC. The Phase 7 pilot and Phase 8 production decision retain their prerequisites. [Development closeout and reproduction](../../research-results/20261030-sod3-cxcr4/gates/20261124/phase-06-analysis/LOCAL_CLOSEOUT.md)
