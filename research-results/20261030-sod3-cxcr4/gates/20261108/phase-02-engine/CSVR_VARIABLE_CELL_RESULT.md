# Constrained CSVR with a variable cell: reference comparison

**Result: the initial 1 fs comparison passed; the initial 2 fs comparison
failed three prespecified velocity checks.** The [prospective protocol](CSVR_VARIABLE_CELL_PROTOCOL.md)
compared 64 seed-labelled runs per engine and timestep for two interacting,
constrained dimers over 100 steps. It checked ensemble means for coordinates,
velocities, forces, box lengths, kinetic energy and all pressure tensor
components against pinned double-precision GROMACS 2024.5. The engines use
different pseudorandom streams, so individual trajectories were not paired.

The [initial record](sync-csvr-reference.json) retains every check. At 2 fs,
three final-step mean-velocity differences were 0.02194–0.02404 nm/ps against
a predeclared limit of 0.02000 nm/ps. Their differences were approximately
1.1 combined descriptive seed standard errors. All other declared checks
passed. This standard-error comparison is diagnostic, not proof that the
failure is random or that the methods are statistically equivalent.
The comparison uses the saved-state timing convention previously tested
without stochastic coupling; it does not independently prove that both
engines report stochastic velocity and pressure at identical stages.

A separate [prospective follow-up](CSVR_VARIABLE_CELL_FOLLOWUP_PROTOCOL.md)
used 256 new seed labels at 2 fs and the same bounds and observables. Its
[record](sync-csvr-followup-reference.json) passed every check; the largest
mean-velocity difference was 0.00152 nm/ps. The follow-up was designed after
the initial failure and is not an untouched confirmatory study. It does not
replace the original failure or establish equivalence. The initial
[setup correction](CSVR_VARIABLE_CELL_SETUP.md) is also retained: one seed was
run before a validator list-to-array indexing error was fixed, without changing
scientific settings or thresholds.

The reference emitted the expected warning that center-of-mass removal was
disabled and that the Berendsen barostat does not generate a strictly correct
ensemble. The comparison checked those warnings during each run but did not
save the original preprocessing transcripts. A [post-hoc audit](sync-csvr-settings-audit.json)
checks every saved processed configuration against its recorded hash and
settings, checks that each reference run exercised nonzero force and cell
scaling, and retains two repeated warning transcripts. The sensitivity check
was added after the [initial audit](sync-csvr-settings-initial-audit.json);
neither audit turns the repeats into independent validation. Raw run files remain only in the
recorded temporary directories and may be removed; the records include input
and executable hashes and all comparison checks. The strong 110/90 bar pressure targets and 0.003 bar^-1
compressibility are diagnostic. These 100-step, four-atom cases do not validate
long-time sampling, membranes, production pressure coupling, WALP23 or the
actual study systems.
