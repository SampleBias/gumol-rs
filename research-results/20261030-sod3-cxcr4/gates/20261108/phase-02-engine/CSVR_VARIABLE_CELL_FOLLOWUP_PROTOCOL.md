# Prospective larger-seed follow-up to the 2 fs CSVR comparison

The initial [comparison](sync-csvr-reference.json) passed at 1 fs but failed
three mean-velocity bounds at 2 fs. Their observed differences were about
1.1 descriptive combined seed standard errors. Do not reinterpret that failed
result as a pass or change its thresholds.

Run a separate prospective 2 fs follow-up with the identical physical fixture,
engines, 100 steps, sample steps, observables, timing rules and numerical limits
from [the original protocol](CSVR_VARIABLE_CELL_PROTOCOL.md). Use 256 new
thermostat seed labels 6001 through 6256 in each engine. Keep engine streams
unpaired, check all original quantities (not only the previously failed
components), retain all failures and source/executable/artifact hashes, and
report seed-based standard errors as descriptive evidence. The new seeds and
sample count were chosen after seeing the initial result, so this is a targeted
follow-up, not an untouched confirmatory study. A follow-up pass does not
supersede the original failure, establish statistical equivalence or validate
production, membranes, long-time sampling or the study systems.
