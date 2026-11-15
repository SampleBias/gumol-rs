# Matched-momentum water ensemble final assessment

**Recorded status:** `matched_water_engineering_screens_passed_qualification_open`.

This report summarizes the prospective local water investigation in the [run record](MATCHED_WATER_ENSEMBLE_20261112.md). The previous 220 ps unresolved outcomes remain recorded. Neither a passing engineering screen nor this water fixture establishes membrane equilibration, legacy pressure feedback, GPU qualification or full Phase 2 acceptance.

Final manifest SHA-256: `49a6224aca7917a6ec9ff3cc2364473bdad2205770a3490d91f2d8387c07583c`. Verified output files: 66.

| Timestep | Replica | Status | Native wall seconds | Reference wall seconds | Native COM fraction max | Reference COM fraction max |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 1 fs | 1 | completed | 12328.4 | 19804.6 | 2.04e-32 | 2.28e-32 |
| 1 fs | 2 | completed | 12120.1 | 19823.3 | 3.94e-32 | 2.89e-32 |
| 1 fs | 3 | completed | 12277.0 | 19818.9 | 2.04e-32 | 3.13e-32 |
| 2 fs | 1 | completed | 4953.0 | 9045.0 | 1.94e-32 | 4.54e-32 |
| 2 fs | 2 | completed | 4934.7 | 9066.2 | 1.91e-32 | 2.31e-32 |
| 2 fs | 3 | completed | 4964.8 | 9057.0 | 2.79e-32 | 2.62e-32 |

| Timestep | Metric | Screen | Difference | Interval | Margin | ESS | Stationarity |
| --- | --- | --- | ---: | --- | ---: | --- | --- |
| 1 fs | temperature_k | within_engineering_margin | -1.04383 | [-1.98501, -0.102652] | 5 | met | met |
| 1 fs | potential_kj_mol | within_engineering_margin | 1.94368 | [-9.75427, 13.6416] | 57 | met | met |
| 1 fs | volume_nm3 | within_engineering_margin | 0.0143098 | [-0.0175172, 0.0461367] | 0.071716 | met | met |
| 2 fs | temperature_k | within_engineering_margin | -1.97876 | [-2.87451, -1.083] | 5 | met | met |
| 2 fs | potential_kj_mol | within_engineering_margin | 7.70593 | [-1.76653, 17.1784] | 57 | met | met |
| 2 fs | volume_nm3 | within_engineering_margin | -0.00272107 | [-0.0376416, 0.0321995] | 0.0718033 | met | met |

The analysis retains the frozen warmup, all replicas and the original equivalence, effective-sample-size and stationarity screens. The engines use different thermostats and pressure algorithms despite matching the step-end momentum projection and internal degrees of freedom.
