# Numerical follow-up to the Ewald resource probe

The two initial runs met the time and RSS limits but failed the predeclared
exact stdout-hash check. Their output bytes were not retained, so do not infer
the full numerical differences from their stderr. Preserve that failure.

Before the follow-up run, execute the same pinned diagnostic and state once
more under the same thread, time, address-space and RSS limits. Retain a hash
of its full stdout and compare its parsed energy and every force component to
the hash-verified prior revised stdout. Require maximum absolute energy
difference at most `1e-7 kJ/mol` and force-component difference at most
`1e-8 kJ/mol/nm`, as a narrow repeatability investigation, and apply the
original related-state limits against the retained OpenMM Reference 1e-10
forces and energy. Record all differences and resource observations. These
post-failure limits do not amend or reverse the original failed hash check.
The check does not identify the cause of non-bitwise output, establish
repeatability across platforms, or validate production dynamics.
