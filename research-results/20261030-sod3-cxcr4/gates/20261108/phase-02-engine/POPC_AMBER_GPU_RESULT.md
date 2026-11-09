# Cropped POPC Amber GPU force investigation

The host has an NVIDIA GeForce GTX 1650 (4 GiB, compute capability 7.5),
driver 615.78.08. The sandbox masks NVIDIA device nodes; these runs required
host device access. The required-device CUDA regression suite passed 10
Coulomb and 10 pair-force/provider tests. Some deliberately test CPU fallback;
the Amber tests require completed device execution.

The original [8,273-atom POPC comparison](popc-amber-gpu.json) failed: its
first GPU total-force component was -41.724 versus -14.448 kJ/mol/nm on CPU.
The GPU Lennard-Jones correction had ignored explicit per-pair Amber scales.
After correcting the scale lookup and cache invalidation, the
[same-state follow-up](popc-amber-gpu-corrected.json) passed, followed by
[two related configurations](popc-amber-gpu-related.json). After strict-mode
Coulomb fallback handling was corrected, all three configurations passed
again on the [final binary](popc-amber-gpu-strict.json). Each recorded one
successful GPU pair evaluation and one GPU Coulomb evaluation, with no
fallbacks or errors. Across the three, the largest component difference was
6.78e-8 kJ/mol/nm against CPU and 0.00312 kJ/mol/nm against retained converged
OpenMM Reference direct-Ewald forces. GPU/CPU Coulomb energy, forces and all
nine atomic virial components met their predeclared internal-unit limits.
Each run took about 6.0–6.5 seconds and peak child resident memory was at most
648,556 KiB. The reports retain settings, comparisons and input/source hashes.

The implementation now evaluates Amber's A/B Lennard-Jones coefficients
directly, including the repulsive-only case, and applies explicit pair scales
using CPU semantics. A device regression tests scale changes after cache
creation. The first corrected comparison is a follow-up to an observed
failure; the additional states are related configurations sharing the same
Amber topology. This is a static hybrid calculation: bonded terms, pair
exclusion corrections and the PME reciprocal mesh remain on CPU. These checks
do not establish independent force-field conversion, full GPU energy or
virial, membrane dynamics, WALP23, other devices/cells, production performance
or an NPT ensemble. Strict mode now also rejects a configured Coulomb solver
that cannot execute its real-space kernel on the device; normal mode reports
the fallback in its Coulomb execution counters.
