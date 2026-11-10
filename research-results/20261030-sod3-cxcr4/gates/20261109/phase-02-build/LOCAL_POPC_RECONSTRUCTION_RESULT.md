# Local POPC input reconstruction

The [local conversion protocol](local-popc-conversion-protocol-v1.json) rebuilt
the Amber inputs from the pinned original Zenodo POPC topology and coordinates
using the existing converter and pinned OpenMM/ParmEd/NumPy versions. The
converter restored all 45,568 source pair exceptions; its largest absolute
charge-product, sigma and epsilon differences were 1.19e-9 e², 5.01e-7 nm and
1.27e-9 kJ/mol, within its existing conversion limits. This is an engineering
reconstruction, not membrane or force-field acceptance.

The new coordinate file has the same SHA-256 as the historical 9 Nov input.
Both new Amber topology hashes differ from the historical recorded hashes, so
they cannot be substituted into that hash-locked preparation. The new
normalized topology and the separately retained earlier 8 Nov
`dev_archive/generated/popc-patch-smoke-20261108/source-full.prmtop` have
identical bytes after their first `%VERSION` timestamp line; the SHA-256 of
each remaining body is
`cb6b89e1a5907da594738dfd494e2df1a1eafba576819b6870e58b942740af90`.
That observation is relative to the available 8 Nov file; the missing 9 Nov
topology body has not been independently compared.

The conversion manifest and generated inputs are retained under the ignored
directory `dev_archive/generated/phase2-local-popc-conversion-20261109-1`.
The manifest SHA-256 is
`c67b33c940aea409953d0db32ac831db2c42743744c4acc5d78a9259fc66cc09`.
The directory includes source and script snapshots, converter output and
diagnostics, and requires separate retention.

The [prospective independent comparison](local-popc-source-reference-protocol-v1.json)
then evaluated the new normalized Amber input against the original source
topology in double-precision GROMACS 2024.5. The archived GROMACS executable
and library were used with the current host's system dependencies; the full
environment from the other machine was not recovered. Source and Amber
coordinates and cells agreed within 1.78e-15 nm and 8.89e-16 nm, respectively.
Two reference mesh settings met the frozen convergence limits: zero reference
force components exceeded their limits, maximum component difference was
0.000467 kJ/mol/nm, and the energy difference was 0.002813 kJ/mol against a
0.312304 kJ/mol limit.

All 97,536 Gumol force components met their individual limits against the
finer reference, with maximum absolute difference 0.014057 kJ/mol/nm and RMS
0.000712 kJ/mol/nm. The absolute potential-energy difference was 0.029576
kJ/mol against a 3.123035 kJ/mol limit. The comparator used the original
flexible-water, unshifted-LJ, 1 nm cutoff and no-dispersion settings. The
historical missing-pair negative control was not rerun in this local check.
This is one static configuration; it does not validate constraints, pressure,
equilibration, membranes, ensemble sampling or a production setup.

The independent reference files, commands, system-library listing, original
and converted inputs, executable/source snapshots and tracked patch are in
`dev_archive/generated/phase2-local-popc-reference-20261109-1`; its manifest
SHA-256 is
`d700b35269cb915c74fa94d15bd5d43b3b4a8496640e30cfe59d21b0a9599671`.
The ignored directory requires separate retention. This new result does not
change the missing 9 Nov topology hash or recover the previous minimized
membrane checkpoints.

The [bounded local POPC minimization](local-popc-minimization-protocol-v1.json)
then completed all four coarse-grid stages but remained unresolved. Its final
zero-restraint stage met the recorded contact and serialized-geometry bounds,
but its maximum tangent atom force was 202.47 kJ/mol/nm against 100, and its
maximum residue RMS was 32.56 kJ/mol/nm against 25. Therefore no fine-grid
accepted checkpoint follows. The closed attempt and raw stages are retained at
`dev_archive/generated/phase2-local-popc-minimize-20261109-1`, with manifest
SHA-256 `135682ee9ef50bf3789c97bb8a9b8c61ba205f2036fdf976d61e26c4fdb57457`.
It overlapped the separately bounded WALP preparation; elapsed time is not a
standalone performance measurement.

Its zero-restraint stage-four geometry and contact records satisfy the
preconditions for the separately specified
[optimizer refinement](local-popc-refinement-protocol-v1.json). That follow-up
requires the optimizer-only shifted-LJ force-preservation check and restores
the original model for the final fine-grid screen. Its outcome is separate
from, and cannot erase, this unresolved preparation.

The first optimizer refinement's force-preservation preflight passed with no
components over the original limits. Its first 1,000-iteration stage retained
valid zero-restraint geometry and contact records but still exceeded the force
screens: maximum tangent atom force 184.01 and maximum residue RMS 30.02
kJ/mol/nm. The worker then reached its fixed 900-second wall limit in stage 2;
no partial second stage or fine-grid result was accepted. The timeout attempt
is retained under `dev_archive/generated/phase2-local-popc-refine-20261109-1`,
manifest SHA-256
`1274d7208f0503897e25622d38e91c14f1cc5c9f9d3124509d054173291dc0c2`.
The timeout report did not retain the worker's peak RSS or exact elapsed time.

A [separately bounded continuation](local-popc-optimizer-continuation-v1.json)
starts from the complete stage-one coordinates and repeats the force-preserving
preflight. Its result is independent of the preserved timeout and may remain
unresolved.

The continuation's force-preservation preflight passed, and its first completed
stage again met its geometry and contact checks but did not pass the original
coarse force screens: maximum tangent atom force 196.61 kJ/mol/nm and maximum
residue RMS 26.11 kJ/mol/nm. The worker reached its 900-second limit in the
next stage, leaving no fine-grid result. This closed timeout and its completed
checkpoint are retained at
`dev_archive/generated/phase2-local-popc-continue-20261109-1`, manifest
SHA-256 `f5fe3b68b2e8b425b3168e809a7a5689e8a7238e491bbe7369d07302eb19c6b2`.
The continuation overlapped the water investigation and is not a standalone
timing measurement. POPC remains without an accepted local checkpoint.
