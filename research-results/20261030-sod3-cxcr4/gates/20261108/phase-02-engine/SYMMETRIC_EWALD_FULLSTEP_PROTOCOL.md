# Held-out symmetric Ewald and full-step impulse reference

These are diagnostic research exercises. The Ewald candidate exists only in a
temporary source tree; neither it nor the pressure convention is connected to
the supported workflow. Report failed checks and preserve original limits.

## Ewald

Test two held-out orthorhombic cells, `(29,42,91)` and `(37,48,62)` Å, and
two distinct four-particle configurations with charges `(1,−1,0.5,−0.5)` e,
no Lennard-Jones interactions, bonds, exclusions or dynamics. Fractional
coordinates are `[(.10,.17,.20),(.20,.25,.24),(.57,.41,.72),(.72,.62,.27)]`
and `[(.11,.37,.15),(.43,.22,.47),(.64,.68,.81),(.90,.51,.63)]`. Apply all
six axis permutations, a 10 Å cutoff, one CPU thread and nominal accuracies
1e-5 and 1e-7: 48 cases, each with baseline and candidate arms.

The candidate uses the previously tested longest-axis parameter estimate and
enumerates the full closed cube `[-kmax,kmax]^3`, selecting one representative
of each ±k pair and retaining the existing spherical mask. This is a bounded
trial, not a claim that scalar `kmax` or the existing error estimator is
generally optimal or accurate. Compare to an independently coded NumPy
real/reciprocal sum at each arm's alpha, with reciprocal limits 48 and 56, and
an independently constructed OpenMM CPU Ewald reference at tolerance 1e-9.
Reference cubes must converge within 1e-8 kJ/mol and 1e-7 kJ/mol/nm per force
component, and agree with OpenMM within `0.01+1e-5|E_ref|` kJ/mol and
`0.01+1e-4|F_ref|` kJ/mol/nm. Apply the same OpenMM bounds to each arm. For each
configuration/cell/accuracy require all permuted energies within 1e-8 kJ/mol
and forces, rotated back, within 1e-7 kJ/mol/nm. Record every failed case. A
candidate pass requires all reference, accuracy and permutation checks; it
does not validate triclinic cells, virials, 1–4 terms, pressure or dynamics.

## Independent full-step pressure reference

Implement the specified version-1 research convention independently in NumPy:
analytical mass-metric projection for a two-atom dimer and mass-weighted rigid
body Procrustes projection for a three-site rigid water; solve velocity
constraints with an independent dense Jacobian system. Use fixed conservative
balanced atomic forces so physical forces and velocities are nonzero, no
thermostat, an initial projected velocity and two consecutive steps (identity
cell scale followed by previous-step-pressure feedback). Test 1 and 2 fs,
zero and 0.003 bar^-1 compressibility, two orthorhombic cells and both molecular
systems. Reference targets are 110/90 bar and τ=1.3 ps; these are diagnostic,
not membrane parameters. Include a configuration straddling a periodic image.

At every projection stage, independently compare positions and velocities
against OpenMM's Reference-platform position and velocity constraint
operations at tolerance 1e-12, preserving each implementation's state. Compare
full saved states and A/D/S/B impulses, their molecular virial moments, kinetic
and physical virials, and the final pressure tensor at identical stage labels.
Use bounds 1e-9 nm, 1e-7 nm/ps, 1e-6 Da nm/ps and 1e-4 bar per component;
require bond and radial-velocity residuals under 1e-9 in their natural units,
net internal impulses under 1e-9 Da nm/ps, and pressure decomposition/virtual
work identities within 1e-8 kJ/mol. The second step must change the cell for
nonzero compressibility and preserve it when compressibility is zero. Failures
are evidence, including any mismatch between OpenMM projection and the defined
mass-metric projection. Compute/reconstruct each reference's pressure using the
specified ledger; agreement does not independently establish that ledger is a
physically correct pressure estimator.

Preserve input, source, reference-binary and artifact hashes and test outcomes.
The setup remains small and thermostat-free; it cannot validate pressure
ensembles, a membrane, the study systems or the completed application.
Reviewer selection remains deferred.

Background: the [OpenMM Context API](https://docs.openmm.org/development/api-c%2B%2B/generated/Context.html)
documents separate position and velocity constraint operations; the
[GROMACS implementation notes](https://manual.gromacs.org/current/reference-manual/details.html)
discuss the constraint virial and periodicity. Neither establishes this
proposed step's pressure convention.
