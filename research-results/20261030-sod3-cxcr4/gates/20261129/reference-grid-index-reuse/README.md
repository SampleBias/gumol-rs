# Reference CXCR4 grid-index reuse

Reusing wrapped grid indices reduced median time for the native reciprocal electrostatics mesh by **18.6% at the 310.15 K checkpoint** and **11.7% at the 330 K checkpoint**. All 16 measured outputs matched their respective archived baseline byte for byte. The experiment ran locally and used **$0 of cloud compute**. [Per-trial timings and digests](profile.json)

| Frozen checkpoint | Mesh, original → reuse | Mesh time saved | Charge spreading plus force gathering, original → reuse | Spread and gather time saved |
| --- | ---: | ---: | ---: | ---: |
| 310.15 K | 2.292 → 1.866 s | 18.6% | 1.226 → 0.840 s | 31.4% |
| 330 K | 2.137 → 1.888 s | 11.7% | 1.097 → 0.834 s | 24.0% |

Each value is a median of four evaluations. Within each checkpoint, all four reuse trials finished faster than the fastest original trial. The original mesh timings spanned 2.057–2.442 s at 310.15 K and 2.082–2.162 s at 330 K. The difference between percentage savings at the two checkpoints cannot establish a temperature effect.

## Measurement and verification

The baseline recomputes periodic grid indices while spreading charges onto the mesh and gathering forces back onto atoms. The candidate computes 18 wrapped axis offsets for each charged atom during charge spreading, then reads them in both passes. The table reserves space for all 266,965 atoms, adding 38,442,960 bytes (36.7 MiB) on this host. Each timed evaluation rebuilds the offsets. The FFT implementation, mesh, spline order, charges and positions are identical across both modes. [Experimental patch](experiment.patch)

The source revision was `f2f2c75a71dab766521adefc7a3c402585e1d208`. Both modes ran in the same Rust 1.97.0 release test executable on one Intel Core i7-6700 thread pinned to logical CPU 3. The runs used the two verified step-32 reference checkpoints, a 256 × 270 × 350 grid, 0.5 Å target spacing and sixth-order interpolation. Each mode received one warmup. The timed order was ABBAABBA at 310.15 K and BAABBAAB at 330 K, with A denoting the original implementation. Each trial forced a fresh mesh evaluation, followed it with two cached scalar/tensor reads, and wrote the output after stopping the timer. Solver initialization, trajectory integration and I/O fall outside those timings. [Earlier protocol and input hashes](../reference-step-profile/profile.json)

Verification covered one finite reciprocal energy, all nine virial entries and 800,895 reciprocal force components per evaluation. The two modes gave identical bytes across all eight timed evaluations per state and matched the earlier reference output for that state. All eleven existing PME tests passed with each mode enabled, including finite differences, virial agreement and cache invalidation. [Verifier](verify.py) · [Local test logs and raw outputs](/home/s4mpl3bi4s/.cache/rust-tmp/gumol-index-reuse.h6c0cdJX)

The release build, formatting check and patch application check passed. Clippy reported two style warnings in the experimental patch concerning the length of the instrumented mesh function and the missing reason on the opt-in benchmark test.

For the paper, this supports a CPU mesh performance claim at two frozen states. A paired full-step comparison on the intended GPU host is the next measurement for quantifying trajectory throughput. The existing planning figures remain 0.04453 ns/day and $5,928 of GPU compute for four 1 ns NVT pilots before equilibration. [Sustained reference benchmark](../../20261128/reference-throughput/README.md)

## Replay

From the repository root, audit the saved timing logs, frozen fixtures and binary outputs, then compare the regenerated report.

```sh
gate=research-results/20261030-sod3-cxcr4/gates/20261129/reference-grid-index-reuse
work=/home/s4mpl3bi4s/.cache/rust-tmp/gumol-index-reuse.h6c0cdJX
python3 -B "$gate/verify.py" "$work" > "$work/replayed.json"
cmp "$work/replayed.json" "$gate/profile.json"
```

To repeat the timing in a fresh checkout of the source revision above, apply `experiment.patch` and build with `cargo test --offline --locked --release -p gumol-core --features pme --lib --no-run`. Stage the three pinned input files (`positions.f64`, `charges.f64` and `cells.f64`) per checkpoint in a fresh output directory. Set `PROFILE_FRAME` to that checkpoint directory and `PROFILE_SEQUENCE` to `abABBAABBA` for the physiologic state or `baBAABBAAB` for the thermal state. Run the release test binary under `taskset -c 3` with `--ignored cost_probe::frozen_reference --nocapture --test-threads=1`. The lowercase trials warm the two modes. [Local frozen input files](/home/s4mpl3bi4s/.cache/rust-tmp/gumol-ref-profile.sKbsnEzf)
