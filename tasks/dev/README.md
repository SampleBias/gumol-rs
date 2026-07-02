# Developer Task Index

This directory contains independent task lists for numbered developer agents working on Gumol-rs v0.2.0.

**Read first:** [../PRD.md](../PRD.md)

## Execution order

| Phase | Agents | Can start when |
|-------|--------|----------------|
| 1 | **01**, **02** | Immediately (parallel) |
| 2 | **03**, **04**, **05** | Dev **01** doc reconciliation done (parallel) |
| 3 | **06** | Dev **03** Ewald work done |
| 4 | **07** | Dev **02** input tests done |
| 5 | **08**, **09** | Dev **07** cascade CLI done (parallel) |

## Task files

| Agent | File | Role |
|-------|------|------|
| 01 | [01_todo.md](./01_todo.md) | Docs & spec hygiene |
| 02 | [02_todo.md](./02_todo.md) | Input layer modernization |
| 03 | [03_todo.md](./03_todo.md) | Core performance (force loop + Ewald) |
| 04 | [04_todo.md](./04_todo.md) | GPU enhancements |
| 05 | [05_todo.md](./05_todo.md) | Radiation physics |
| 06 | [06_todo.md](./06_todo.md) | Benchmarks |
| 07 | [07_todo.md](./07_todo.md) | Cascade TOML/CLI |
| 08 | [08_todo.md](./08_todo.md) | Integration tests |
| 09 | [09_todo.md](./09_todo.md) | Examples & workflows |

## Progress updates

Each agent updates their own file only:

1. Check off completed tasks (`- [ ]` → `- [x]`)
2. Add a row to the **Progress log** table with date, status, and notes
3. Open PR from branch `dev/NN-short-description`
4. Do not edit other agents' todo files

## Conflict rules

See [../PRD.md §8](../PRD.md#8-conflict-prevention-rules) for file ownership boundaries.
