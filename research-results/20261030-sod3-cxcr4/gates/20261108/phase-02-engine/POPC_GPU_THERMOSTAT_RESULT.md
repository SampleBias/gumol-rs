# Cropped POPC GPU thermostat and pressure compatibility

**Preparation correction, 9 Nov 2026:** The [cropped-input audit](cropped-popc-water-audit-20261109.json)
found that the OpenMM Amber preparations behind the three related fixtures
omitted all 1,239 water H–H constraints despite requesting rigid water. Their
saved pre-Gumol water geometries do not meet the 1e-4 rigid-distance screen.
Gumol's later runs used 6,505 constraints, including those H–H distances, but
the source fixtures must not be described as rigid-water minimized or
equilibrated. The one-step/static comparisons on their recorded projected
states remain limited engineering checks.

The [first ten-step run](popc-gpu-thermostat-smoke.json) completed with the
saved constraint monitor and no GPU fallback, but its first recorded
temperature was 223.37 K after constraint projection, despite a nominal
303.15 K initialization. This uncovered an initialization-order issue in
the diagnostic setup; it was not evidence that the cropped membrane was
equilibrated.

The [prospective follow-up](POPC_GPU_PROJECTED_TEMPERATURE_PROTOCOL.md) used
the explicit projected-temperature initializer. Its
[result](popc-gpu-projected-temperature.json) started at 303.151 K after the
initial half-kick and completed ten 0.1 fs steps. All 6,505 saved constraints
passed the existing relative-distance guard at each step; both pair and
Coulomb counters recorded 11 GPU evaluations and no fallback or errors. The
run used a GTX 1650 and took 37.3 seconds with 696,096 KiB peak process RSS;
the reported GPU has 4 GiB VRAM. CUDA virtual memory was not capped and peak
VRAM was not measured. PME reciprocal work, bonded forces, virials and
exception corrections remain on the CPU.

After removing a duplicate virial calculation, the [same ten-step check](popc-gpu-virial-efficiency.json)
passed its predeclared comparisons against the preceding run. The largest
pressure difference was 4.56e-8 bar and the largest temperature difference
was 1.12e-10 K; both GPU counters remained (11, 0, 0). Elapsed wall time was
30.1 seconds versus 37.3 seconds in the immediately preceding run. These two
short runs are an engineering observation, not a production benchmark.

This is a one-femtosecond engineering check of a cropped, un-equilibrated
configuration. Its first diagonal pressures were approximately 1,563, 1,930
and -304 bar, and its temperature fell to 295.64 K during the ten steps.
These observations are not validated equilibrium pressures or proof of
long-time stability. The run does not establish POPC observables, WALP23,
correct NPT sampling, a production timestep, or the compute/storage budget for
the physical membrane benchmark. Both the original result and the follow-up
are retained rather than combining their distinct initialization methods.
