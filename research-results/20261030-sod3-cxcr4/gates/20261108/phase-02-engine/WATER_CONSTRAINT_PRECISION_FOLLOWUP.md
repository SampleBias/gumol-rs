# Post-hoc rigid-water reference precision audit

After the prespecified full-step comparison failed its water bond tolerance,
compare each stored OpenMM Reference-platform water bond length with both the
requested binary64 target and that target rounded to IEEE-754 binary32 and
converted back to binary64. Require agreement with the rounded target within
1e-12 nm in every recorded water frame. Separately query the OpenMM `System`
constraint parameters before creating a context, then apply constraints to a
configuration initially at the requested lengths; record the API parameters
and resulting distances. The original failed check and limits remain unchanged.

Matching binary32 rounding is an observed numerical fingerprint, not proof
of where or why OpenMM performs a conversion. The check does not validate the
proposed pressure convention, coupled dynamics or an ensemble.
