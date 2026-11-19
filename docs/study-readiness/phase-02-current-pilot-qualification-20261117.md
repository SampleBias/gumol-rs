# Current pilot numerical qualification — 17 November 2026

These are scoped CPU engineering checks. They do not establish GPU execution,
an equilibrated membrane, the full Phase 2 scientific acceptance criteria, or
independent VERS review. The workspace contains uncommitted changes; the saved
source files, binary hashes and input hashes in the evidence must be used to
identify the tested engine rather than the Git revision alone.

The updated release `phase2_membrane_trials` example was run on the prepared
32,512-atom POPC configuration with eight molecular pressure trials. The
independently assembled OpenMM 8.6.1 Reference model was evaluated on coarse
336×336×420 and fine 384×384×480 PME grids. The existing checks passed for
forces, trial energy changes, Metropolis decisions and mesh convergence: no
force components exceeded their limits; the largest absolute force difference
was approximately 0.003002 kJ/mol/nm and the largest energy-change difference
was approximately 0.000146 kJ/mol. Six of eight proposals were accepted, with
both lateral and normal proposals represented. This is a bounded conditional
trial, not the 1,000-step moving GPU pilot.

The source-pinned manifest and associated raw outputs are retained locally at
`dev_archive/generated/phase2-current-qualification-20261117/popcpilot-reference/`.
The manifest SHA-256 is
`2f00a588a3c5875e7e895616adcb4138301cf04acc130e6c6d15b85d6dbcf8e0`.
The output retains the original `/tmp` paths used during execution; the copied
evidence has the same manifest bytes. These generated files are not a durable
independent archive.

Separately, the GPU pilot's independent-energy checker was calibrated with the
saved pressure-input geometry, using the same geometry as both synthetic
boundary records. Gumol's shared energy differed from the fine-grid OpenMM
Reference energy by 0.250065 kJ/mol, below the 3.140112 kJ/mol limit; the grid
difference was 0.001068 kJ/mol. This tests the comparison at one geometry and
must not be reported as a final-state or GPU result. The retained local
`energy-calibration/reference.json` SHA-256 is
`21c912c0c460c385ccabc2c824c89bddaf40e5d0456ca1e51a7dc6ac0c428397`.

The exact executed reference command was:

```text
dev_archive/generated/phase2-reference-env-20261110/bin/python scripts/phase2_membrane_reference.py --kind popc --output /tmp/gumol-phase2-current-popc-reference-20261117 --binary target/release/examples/phase2_membrane_trials --reference-mesh-followup
```

The sample, restart replay, device counters, cloud artifact transport and
one-hour bound still require qualification on the target GPU. Independent VERS
and QC acceptance remain open for the new candidate.
