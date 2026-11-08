# Audit of existing Ewald regressions

First run the unchanged 42 Ewald tests on the isolated revised candidate and
retain every result. Inspect parameter-choice failures against the documented
changed selection policy, without treating changed expectations as proof of
accuracy. Independently calculate the three-charge water fixture's self,
excluded-pair and reciprocal energies in NumPy, using both the original
half-open and proposed closed reciprocal vector sets at kmax 10 and alpha
π/8 Å⁻¹. Compare each analytical total against its corresponding existing
test observation to `1e-12` internal energy units, and audit the signed
difference. This addresses whether the exact-energy regression is explained
by enumeration; it does not prove that either finite sum is converged.

Only after the independent calculation, introduce test-only changes in a
separate temporary tree: assert the revised cutoff safety properties and
compare the three-charge energy to the independently computed closed-sum
value within `1e-12` internal units. Run the full Ewald subset and retain both
original and test-adapted logs, source and patch. Do not modify production
tests or overwrite prior results. A successful adapted suite is necessary but
not evidence of broader production validation.
