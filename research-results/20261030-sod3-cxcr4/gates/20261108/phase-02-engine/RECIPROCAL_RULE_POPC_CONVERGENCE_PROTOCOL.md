# Follow-up: Reference-platform convergence

After observing the CPU/Reference difference, compare OpenMM Reference at
1e-10 against the retained 1e-9 Reference result and both existing candidate
snapshots on the same fixed POPC state. Use the existing energy and componentwise
force limits; preserve all earlier results. This is a convergence check within
one implementation, not an independent engine or membrane validation. Limit
the calculation to 180 seconds.
