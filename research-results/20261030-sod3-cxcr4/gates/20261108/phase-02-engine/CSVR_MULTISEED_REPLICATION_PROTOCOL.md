# Larger targeted replication after the 512-seed result

The [512-seed targeted study](CSVR_MULTISEED_TARGETED_PROTOCOL.md) was
completed before this protocol was written. Its three original-fixture
velocity differences exceeded `0.02 nm/ps` with the opposite sign from the
initial 64-seed failure; the prespecified intervals did not fit within the
investigation margin. The 256-seed follow-up had passed point-estimate bounds.
This replication was designed after observing those outcomes; it is not an
untouched confirmatory study and cannot erase any prior result.

Repeat the exact original 2 fs fixture, physical settings, sampling times,
three targeted velocity endpoints, unpaired variance calculation, fixed
`2.15` multiplier, strict `(-0.02,0.02) nm/ps` interval criterion and original
point-estimate bounds of the targeted protocol. Use 2,048 new Gumol seed
labels `50001..52048` and 2,048 different GROMACS seed labels
`60001..62048`. No labels overlap earlier studies. With these counts, Welch
degrees of freedom are at least 2,047; the fixed multiplier remains
conservative under the same statistical assumptions. Record each endpoint's
means, descriptive standard errors, intervals and Welch degrees of freedom.
Report the 32 consecutive blocks of 64 labels as descriptive variability,
not independent confirmations. The replication passes the targeted check
only if all three intervals lie strictly inside the existing investigation
margin. A failure to pass is inconclusive about equivalence.

Verify the exact reference settings and expected warnings, sample identities,
nonzero forces and cell changes, image disambiguation, executable and input
hashes, and incomplete execution behavior. Keep every outcome. This one
fixture and three selected observables cannot validate general stochastic
dynamics, production pressure coupling, membranes, study systems or the
completed application. Reviewer selection remains deferred.
