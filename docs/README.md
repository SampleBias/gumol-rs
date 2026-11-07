# Gumol documentation

| Document | Audience | Contents |
|----------|----------|----------|
| [GUIDE.md](./GUIDE.md) | Users and contributors | TOML workflows, crate map, build/test, benchmarks |
| [AGENT_CLI.md](./AGENT_CLI.md) | Automation users | CLI behavior, output and exit-code contract |
| [STUDY_DECISION_RECORD.md](./STUDY_DECISION_RECORD.md) | Study contributors | Approved direction and outstanding scientific decisions |
| [study readiness plan](./study-readiness/README.md) | Study contributors | Approved phases and gates before production |
| [FINAL_PUSH_GATE_LEDGER.md](./FINAL_PUSH_GATE_LEDGER.md) | Study contributors | Scientific gates and validation evidence |
| [ASSEMBLY_OFFLINE_PROVENANCE_DESIGN.md](./ASSEMBLY_OFFLINE_PROVENANCE_DESIGN.md) | Analysis contributors | Offline analysis provenance and trust limits |
| [advanced-radiation-parameters](./advanced-radiation-parameters/README.md) | Contributors and agents | Radiation features and viewer contract |
| [../doc/VALIDATION.md](../doc/VALIDATION.md) | Everyone | What CI regression-tests vs exploratory models |
| [../Contributing.md](../Contributing.md) | Contributors | PR checklist and formatting |
| [dev_archive](../dev_archive/README.md) | Maintainers | Historical plans, handoffs and acceptance records |

**Source of truth:** code and tests beat markdown. When docs disagree with `main`, trust CI ([`doc/VALIDATION.md`](../doc/VALIDATION.md), [`.github/workflows/ci.yml`](../.github/workflows/ci.yml)).
