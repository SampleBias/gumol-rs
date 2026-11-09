# Device-required Amber PME special-pair interface check

After the CPU Amber order-6 candidate passes the synthetic reference check,
run that same isolated source with `gpu,pme` on actual CUDA hardware. Use the
first six-particle Amber fixture frame with SCEE 1.2 and 2.0, two deliberate
wrong-topology controls (SCEE 1.0 and missing explicit 1–5 exclusion), and a
net +0.5 e version of SCEE 1.2. Retain and hash all generated inputs and the
test executable. Use the imported PME solver at 10 Å cutoff, order 6,
0.5 Å target spacing and requested accuracy 1e-5. Lower the GPU threshold to
two atoms. Require a CUDA device and an actual device result; compare the GPU
combined energy, every force component and all nine virial components with
the CPU Coulomb solver using `1e-8+1e-8|CPU|` in internal units. Also require
both incorrect-topology controls to change at least one CPU force component by
more than `1e-5` internal units relative to the matching correct case.

This checks that the device real-space and host reciprocal interface retains
the imported pair rules and background on these cases. The PME mesh remains
on the CPU; the GPU/CPU comparison is not an independent numerical reference
and cannot validate a realistic trajectory or production GPU performance.
