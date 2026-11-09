# Isolated PME background candidate

After the direct-Ewald candidate's static and device-interface checks, extend
the same explicitly research-only uniform-background convention to PME total
energy, atomic virial and reciprocal interfaces. Compare separate corrected
and uncorrected PME binaries on the already declared `(47,53,71)` Å frame-0
neutral and ±0.5 and ±1 e cases, using 10 Å cutoff, requested accuracy 1e-5,
order 4 and target grid spacing 0.5 Å. Compare against the retained converged
OpenMM direct-Ewald energy, force and diagonal finite-strain virial references
in the direct-Ewald candidate report; verify fixture hashes match. Apply the
same candidate bounds `0.01+1e-5|E|`, `0.01+1e-4|F|` and
`0.01+1e-4|W|`, all in the units of that report. Require the corrected minus
uncorrected energies and diagonal virials to match the background term within
1e-8 kJ/mol and force components to remain unchanged within 1e-8 kJ/mol/nm.
Require the corrected comparison and all numerical identity checks for every
case, plus at least one charged uncorrected energy or virial failure as a
sensitivity control. Record source, binary and fixture hashes, raw values and
failures. This reuse is a targeted mesh/interface check, not independent
production validation, mesh-grid convergence, or a full pressure test.
