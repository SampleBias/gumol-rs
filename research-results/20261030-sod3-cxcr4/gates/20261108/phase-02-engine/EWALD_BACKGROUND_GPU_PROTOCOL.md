# Device-required direct-Ewald background interface check

After the isolated candidate passes its static OpenMM checks, test its GPU
real-space plus CPU-reciprocal path on three two-particle orthorhombic cases
with net charges 0, +0.5 and -0.5 e. Use fixed Ewald alpha 0.4 Å⁻¹, kmax 20,
10 Å cutoff and a 40 Å cubic cell. Set the accelerator threshold to two,
require CUDA initialization and a device result, and compare device-combined
energy, all force components and all nine virial components with the CPU
candidate at `1e-8 + 1e-8*|CPU|` in internal units. Missing CUDA or fallback
must fail, not skip. Record device, driver, source and test hashes and test
output. This is a GPU/CPU interface and actual device-use check, not an
independent numerical reference, PME validation, a production-system test,
or validation of the host's GPU capacity.
