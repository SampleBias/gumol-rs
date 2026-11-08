# Additional synthetic validation of the revised rule

After seeing the related POPC-state results, prospectively test new synthetic
orthorhombic cells `(37,46,92)` and `(44,59,67)` Å, charge patterns
`(.9,−.9,.5,−.5,.2,−.2)` and `(1,−.6,−.4,.6,−.35,−.25)` e, the two existing
six-particle coordinate templates and axis permutations `(0,1,2)` and
`(1,2,0)`: 16 new static cases. Use a 10 Å cutoff and compare the old and
revised candidates at requested accuracy 1e-5 against OpenMM Reference direct
Ewald at 1e-10. Independently evaluate the corresponding screened real and
reciprocal energy and forces at the revised alpha using closed half-space
cubes 64 and 80. Require those sums to converge within `1e-8 kJ/mol` and
`1e-7 kJ/mol/nm` per force component, and use the existing `0.01+1e-5|E|`
and `0.01+1e-4|F|` comparison bounds for both references and candidates.
Require axis-permuted revised results to agree within `1e-8 kJ/mol` and
`1e-7 kJ/mol/nm`. The revised rule passes only if every check passes.

These cells and charges differ from the prior six-charge study but retain the
same two geometry templates; they are synthetic static checks, not independent
membrane models or proof of an error bound. Record all inputs, signed/absolute
differences, reference versions, alpha, kmax, timing and failures.
