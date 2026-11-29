# Four construct thermal study amendment

**28 November 2026 • version 1 • prepared for scientific review.** The authors directed local development of the four-construct manuscript plan against `Scimed_Gumol.pdf` (13 pages, SHA-256 `81305b331d7134f6f62e9b77c8e7243d4ba075875148b6377a847f18f8b04cdb`). This amendment supplies the replacement manuscript text, planning assignments and next qualification proposal. The original 80-trajectory design and its approvals remain in the project history. No scientific pilot qualifies at this amendment date. [Approved scope of local work](manuscript-completion-plan-v1.md) · [Manuscript text and Table 4](manuscript-text-v1.md) · [Run matrix](manuscript-matrix-v1.csv) · [Costed qualification test](cxcr4-qualification-proposal-v1.md)

## Decisions before comparative production outcomes

| Decision | Previous working design | Amended manuscript design |
| --- | --- | --- |
| Comparisons | Two ranked candidates in each of two families, plus references and controls | SOD3 C195S versus reference and CXCR4 E343K versus reference. Each is an existing single-site, length-preserving candidate. C195S uses mature SOD3 numbering. |
| Scope reduction | SOD3 R213G and N180A/R186A and CXCR4 R334X and E343D also had screen assignments | Omit those four constructs from the paper's screen. Their evidence and assignments remain archived. E343D retains its engineering comparator role. |
| Conditions and sample size | Five replicas per construct at 310.15 K and 330.00 K, 20 ns each | Retain both temperatures, five replicas and the 20 ns window. Four constructs give **40 production runs, 800 ns and 80,000 scheduled frames**. Equilibration is additional. |
| Pilots | Four constructs including CXCR4 E343D, two seeds per temperature | Replace the four E343D pilot cells with E343K cells. **16 pilots, 16 ns and 1,600 frames**, including four reference CXCR4 pilots first. |
| Multiplicity | Two candidate contrasts adjusted within each family | One contrast per protein, Holm-adjusted across the two primary tests in the paper. Pointwise intervals stay unadjusted. Report both directional decisions independently. |
| Interpretation | The manuscript proposed composite ranking and mixed-effects modeling. The later protocol prioritized core RMSD. | Use four-group Welch inference on per-replica mean RMSD. Secondary outputs are descriptive. The previous within-family two-candidate tie rule has no role with one candidate per family. |

The original protocol, study matrix, proposed criteria and dated approval are pinned in the [Phase 1 decision](phase-01-approval-v0.3.md). The earlier structural, pressure, restart, alternate-backend force and SOD3 metal checks were visible when this amendment was prepared. No qualified comparative production effects were available. The numerical, sampling and precision requirements for retained constructs continue to apply. Confirm the revised multiplicity family and treatment of incomplete results during statistical review. Confirm model and application qualification, released starting states, sufficient resources and production authorization before collecting comparative data. [Change control](phase-01-change-control-v0.2.md) · [Prior evidence and disposition](phase-08-production-readiness.md)

## Matrix and statistical rehearsal

The original matrix digest is `80f74969186f732d765960531404c585cc7e1268aebc4a9c7a777c869de9c5b0`. The amended CSV digest is `b9291cdf2b5e8727dbf083aa9318e6cb8f1f9dac3e96d8e3ffc113b219fd0c9d`. The audit compares all retained fields, checks the full Cartesian design, and regenerates the new E343K seeds using the original key and counter rule. All 192 historical seeds are reserved, including seeds outside the reduced panel. The new matrix contains 52 retained rows and four new rows, with 112 distinct assigned streams. Distinct seed labels alone do not demonstrate statistical independence.

From the repository root, run the first command with Python 3 and the second with Python, NumPy and SciPy. The rehearsal reuses the existing frame-summary, Welch, bootstrap and Holm calculations and applies the amended decision to two comparisons. The Phase 6 manifest, reader and reporter now accept the amended matrix with `--design manuscript-v1`. The local reproduction writes the 40-row replica table, two contrasts and the interval figure. Scientific publication still requires qualified production data. [Reporting commands](phase-06-input-and-reporting.md#four-construct-manuscript)

```sh
python3 -B docs/study-readiness/check_manuscript_amendment.py audit
python3 -B docs/study-readiness/check_manuscript_amendment.py rehearse
```

In the synthetic exercise, 40 artificial replica traces encode interactions of −0.400 and 0.000 Å. Each contrast had standard error 0.07071 Å, 16 degrees of freedom and interval half-width 0.14990 Å. The adjusted p-values were 0.00007142 and 1.00000, respectively. Removing a replica from either protein withheld the joint decision. Those values verify arithmetic and handling of missing data. They provide no measured protein effects. The replay used Python 3.12, NumPy 2.5.4 and SciPy 1.18.1. [Audit and replay code](check_manuscript_amendment.py)

The native study planner requires the TOML construct list and CSV screen assignments to agree. With the four-construct planning manifest, it reproduced all 16 pilot assignments, all 40 production assignments and all 112 velocity and thermostat seeds. The four E343K pilot assignments cover both temperatures and both replica indices. The manifest contains placeholder structure paths. Releasing any trajectory requires its own prepared inputs and equilibration evidence. To reproduce the planning check from the repository root, set `worker` to the built `study_segment` executable. [Four-construct planning manifest](../../examples/study_panel_manuscript_v1.toml) · [Run assignments](manuscript-matrix-v1.csv)

```sh
python3 -B scripts/study_attempt.py plan "$worker" examples/study_panel_manuscript_v1.toml \
    --matrix docs/study-readiness/manuscript-matrix-v1.csv
```

## Publication and release decisions

Use the replacement text in the manuscript source. Identify the 330 K perturbation as heat in the introduction and captions. At submission, fill the methods with the released topology and parameter identities, installed software and execution measurements. Replace Section 3 and the illustrative plots with qualified per-replica results or identify the submission as a protocol and feasibility paper. Keep the MSC illustration conceptual. Select snapshots by a prespecified reproducible rule, report the rule with the figure, and reproduce the primary table from recorded inputs before finalizing the abstract and conclusion. [Manuscript text](manuscript-text-v1.md)

Native Gumol met the two-checkpoint force and relative-energy criteria on reference CXCR4, and the approved throughput benchmark launched on 28 November. Section 3 now reports the completed numerical comparison. The first scientific dataset remains the four 1 ns reference pilots after accepted equilibration and pilot release. E343K needs its own force and membrane checks. SOD3 has a separate metal-state and force-reference decision. [Manuscript results](manuscript-text-v1.md#3-results) · [Benchmark execution record](../../research-results/20261030-sod3-cxcr4/gates/20261128/reference-throughput/run-status.json)
