# Device-required PME background interface check

On the separate PME-background candidate, evaluate neutral, +0.5 e and
-0.5 e two-particle systems in a 40 Å cubic cell, with a 10 Å cutoff,
0.4 Å⁻¹ alpha, fourth-order mesh and target 0.5 Å grid spacing. Require a
real CUDA device and a device result, and compare its combined energy, every
force component and all nine virial components with the CPU candidate using
`1e-8 + 1e-8*|CPU|` in internal units. Set the GPU minimum to two particles;
unavailable CUDA or fallback fails. Record the test executable, source and GPU
identity. This checks the device/host interface on these fixtures only; the
mesh is still evaluated on the CPU and the test is not an independent reference
or evidence of production-ready PME, pressure coupling or GPU capacity.
