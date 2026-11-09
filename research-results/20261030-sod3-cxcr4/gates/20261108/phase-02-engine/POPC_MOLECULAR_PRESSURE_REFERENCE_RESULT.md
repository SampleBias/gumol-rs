# Cropped POPC molecular-pressure reference

**All three diagonal components passed the targeted static comparison.**
The [protocol](POPC_MOLECULAR_PRESSURE_REFERENCE_PROTOCOL.md) used one
post-constraint 8,273-atom cropped POPC/water state, Gumol's actual CPU
order-6 PME import at requested accuracy 1e-9, and an independent OpenMM
Reference direct-Ewald energy calculation at requested accuracy 1e-10. The
reference pressure combined molecular center-of-mass kinetic stress with
energy differences under independently constructed centroid strains.

| Axis | Gumol pressure (bar) | Reference pressure (bar) | Difference (bar) | Limit (bar) |
| --- | ---: | ---: | ---: | ---: |
| X | 844.1484 | 844.1296 | 0.0188 | 0.1844 |
| Y | 1229.0762 | 1229.1039 | 0.0278 | 0.2229 |
| Z | −1001.9843 | −1001.9836 | 0.0007 | 0.2002 |

The two prespecified strain sizes produced pressure differences of 0.0074,
0.0470 and 0.0033 bar, respectively, within their convergence limits. The
single-sided cutoff audit found zero active crossings for either sign at
both strain sizes. Its synthetic double-crossing control passed; one scalar
crossing check was exercised by the synthetic control. Reconstructing whole
molecules left the OpenMM unstrained energy unchanged to printed precision.
The [machine record](popc-molecular-pressure-reference.json) contains each
energy, pressure, cutoff count, source/input/binary hash, runtime and RSS.
The three independent reference workers took 32.6–48.5 s each and stayed
below the 2 GiB and 120 s per-worker limits.

This is one static, previously used configuration with a shared Amber
topology and strongly anisotropic instantaneous pressure. The result checks
finite-strain consistency at two strain sizes; it does not establish a
separate Ewald-accuracy convergence study for pressure, independent
force-field conversion, an equilibrated membrane, long-time sampling, GPU,
WALP23 or a production ensemble. The earlier larger-strain cutoff crossings
and all original failed investigations remain recorded.
