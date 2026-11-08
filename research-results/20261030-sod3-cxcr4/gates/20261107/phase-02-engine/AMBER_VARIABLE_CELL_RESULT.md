# Experimental controlled Amber variable-cell capture

**Result: the bounded experimental Amber capture and offline path are
implemented; Phase 2 and production validation remain open.** The
[protocol](AMBER_VARIABLE_CELL_PROTOCOL.md) defines a separate explicit
`--experimental-variable-cell` profile, with a new run record schema 3,
capture version 5, segment version 3 and offline analysis schema 4. It owns a
freshly reconstructed Amber system, seeded velocities and CSVR, hydrogen-bond
constraints and the experimental synchronized barostat. Its fixed research
settings are 1.3 ps pressure relaxation, 0.003 bar^-1 compressibility and
110/90 bar lateral/normal targets. These are diagnostics, not membrane or
production settings. The capture holds the final cell, coordinates,
velocities, clock, constraint count, per-frame cell trace and CSVR random state; it is not a restart
bundle.

The offline path verifies the recorded source and trajectory, checks every
finite positive orthorhombic cell against the captured trace, matches the final cell and particle state
to the capture, and applies each decoded frame's cell while analyzing it.
This version requires explicit acceptance of stored coordinates and rejects
whole-molecule or assembly reconstruction. The existing version-1 verified
cell-series export remains fixed-cell only; a separate version-2 variable-cell
export is described in the [later result](../../20261108/phase-02-engine/VARIABLE_CELL_EXPORT_V2_RESULT.md).
Existing fixed-cell record versions and their fixed-cell checks are retained.

The CLI regression exercises a 100-frame Amber trajectory with a bond crossing
the periodic boundary, verifies the changing cell and checks an offline
minimum-image distance against the decoded last frame. It confirms the same
distance differs when the initial cell is incorrectly reused. Tests cover
wrong source and analysis pins, changed capture, topology snapshot, analysis
record and trajectory snapshot; they also recompute capture and source record
checksums after changing an intermediate cell, the final cell or CSVR settings and require semantic
verification to reject the mismatch. Unsupported coordinate reconstruction,
invalid input constraints and a failed capture are rejected. The [setup note](AMBER_VARIABLE_CELL_SETUP.md)
retains the initial single-dimer initialization failure.
The [CLI test record](amber-variable-cli-test-result.json) pins the source,
binary and command used for the release regressions; the test trajectories
are temporary and are not retained in the repository.

After the initial two-dimer capture passed, the protocol and implementation
were strengthened to bind every frame's live cell to the capture. The
end-to-end test was repeated with an additional repinned intermediate-cell
tampering check; no numerical tolerance was relaxed.

The release integration suite, input-crate tests, simulation library tests,
format check and CPU workspace clippy passed. One simulation library test was
ignored. After adding the explicit `verify-diagnostic` component-scope field,
all 56 release CLI tests were rerun and passed. Focused Python regressions also
passed. GPU execution was not tested.

The source and analysis digests provide integrity only relative to trusted
external pins. They do not authenticate the producer or libraries, prove the
saved state resulted from the claimed calculation, prevent concurrent-writer
races, guarantee restart, or establish that this barostat/CSVR sequence
samples a physical ensemble. CSVR's variable-cell ordering has not been
independently validated. This path is bounded to 128 atoms and 10,000 steps;
at the intended 2 fs step that is 20 ps, not the 50 ns replicas required for
POPC. It cannot establish the needed membrane observables. No GPU execution or
study model is validated.

The experimental barostat gained the CSVR branch and its existing thermostat
selection was refactored. Earlier evidence remains tied to its original source
hashes. The pre-existing boundary-crossing and bounded-Berendsen reference
comparisons were rerun after this change and passed; the retained records are
[boundary-crossing](sync-multi-crossing-after-variable.json) and
[bounded Berendsen](sync-berendsen-after-variable.json). These repeats do not
validate the new CSVR/barostat combination.
