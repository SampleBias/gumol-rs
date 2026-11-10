# Local WALP23/POPC assembly

The [prospective assembly protocol](local-walp-assembly-protocol-v1.json)
used the freshly reconstructed POPC input after its independent fixed-state
source comparison, together with the pinned capped WALP23 scaffold. The
existing whole-molecule placement and parameter-audit logic produced a new
30,976-atom assembly: 373 peptide atoms, 114 lipids and 5,109 waters. Seven
lipids were removed from each leaflet, and the minimum retained
peptide/environment heavy-atom separation was 2.5494 Å.

The assembly's particle, exception, bonded-term and Lennard-Jones coefficient
audits passed. They checked 102,298 exception pairs and 119,745 bonded terms;
maximum exception-parameter discrepancy was 1.218e-9 and the bonded parameter
maximum was zero under the existing audit. The worker completed in 31.77 s
with peak RSS 1,361,808 KiB under the predeclared 4 GiB address-space and
240-second wall limits. The system is unminimized and is not an equilibrated
membrane or a validated pressure-coupled ensemble.

The new coordinates and atom mapping have the same hashes as the separately
retained 8 Nov local WALP23/POPC assembly used in its historical static
comparison. The topology files have different complete hashes, but their
bytes after the first `%VERSION` timestamp line have the same SHA-256,
`15b7819aa0bb1d2a10acd3236c435923429bac61089dec7f7db2966f6acdb974`.
This comparison does not recover the missing 9 Nov minimized checkpoint.

The ignored directory `dev_archive/generated/phase2-local-walp-assembly-20261109-1`
contains the outputs, mapping, original inputs, scripts and worker logs. Its
manifest SHA-256 is
`c7c97bd223ce43bef4866171ca16184cefb7c9b3bdcc1dfa27209f3886065d73`.
The generated directory requires separate retention.

The new unminimized assembly subsequently passed the [prospective static
reference protocol](local-walp-static-reference-protocol-v1.json). The
independent OpenMM system was assembled from the peptide XML and the source
POPC Amber parameters, rather than from the combined Amber topology. Its
direct-Ewald reference settings converged within the original limits: maximum
force-component difference 5.10e-6 kJ/mol/nm, with no components over the
reference limit. Against the tighter reference, all 92,928 Gumol force
components passed; the largest absolute component error was 0.003271
kJ/mol/nm and RMS error was 0.000305 kJ/mol/nm. The potential-energy error
was 0.124913 kJ/mol against a 2.878584 kJ/mol limit. This is one unminimized
configuration and does not establish equilibration, pressure or an ensemble.

The new reference results and source/executable snapshots are in the ignored
directory `dev_archive/generated/phase2-local-walp-reference-20261109-1`,
whose manifest SHA-256 is
`f7a03fe6d740a41d603ea5a5d03dbc9c96c708fda786a19f9c0a2f443aa79b79`.

The [bounded local WALP minimization](local-walp-minimization-protocol-v1.json)
completed all four coarse-grid stages but remained unresolved. Its final
zero-restraint stage met the recorded contact and serialized-geometry bounds,
but the maximum tangent atom force was 141.32 kJ/mol/nm against 100, and the
maximum residue RMS was 38.23 kJ/mol/nm against 25. No fine-grid accepted
checkpoint follows. The closed attempt and raw stages are retained at
`dev_archive/generated/phase2-local-walp-minimize-20261109-1`, with manifest
SHA-256 `84a4ea49340f724cc956cc3913da57a3afca4ccf89b962c179f730bdfd3fed98`.
It overlapped the separately bounded POPC preparation; elapsed time is not a
standalone performance measurement.

Its zero-restraint stage-four geometry and contact records satisfy the
preconditions for the separately specified
[unrestrained refinement](local-walp-refinement-protocol-v1.json), which
retains the original final force and fine-grid screens. That follow-up is
separate from, and cannot erase, the unresolved preparation.

The first local unrestrained refinement also completed but remained unresolved.
Its final stage lowered the coarse-model energy and passed the recorded
constraint and contact checks, but maximum tangent atom force was 397.90
kJ/mol/nm and maximum residue RMS was 107.62 kJ/mol/nm, above the unchanged
100 and 25 limits. No fine-grid accepted checkpoint follows. The ignored
attempt is `dev_archive/generated/phase2-local-walp-refine-20261109-1`, with
manifest SHA-256
`5fb61da7d6019006a15c1bab1bc90a3db4d8c362bdd7e6e5057b28d3e7e60020`.

A separate [WALP continuous-optimizer follow-up](local-walp-continuous-refinement-v1.json)
uses that complete zero-restraint checkpoint and first checks that the
optimizer-only shifted-LJ forces match the original model. Its outcome must be
reported independently and cannot erase the unresolved refinement.

That follow-up passed its optimizer force-preservation preflight and the
original-model fine-grid minimization screens. On the serialized checkpoint,
the fine-grid maximum tangent atom force was 95.386 kJ/mol/nm against 100,
and maximum residue RMS was 19.545 kJ/mol/nm against 25. The worker restored
the unshifted Lennard-Jones model and dispersion correction for this screen;
the force-preserving shifted model was used only during optimization. The
checkpoint contains 5,109 waters with explicit H–H constraints. The result,
source snapshots and candidate coordinates are retained at
`dev_archive/generated/phase2-local-walp-continuous-20261109-1`; the manifest
SHA-256 is `cccd56d8098b30856dc3649c2176c0eb7488fab8b70ec191760fe41466c7987e`.
This checkpoint still needs independent prepared-state force and pressure
comparisons, heating, equilibration and membrane validation.
