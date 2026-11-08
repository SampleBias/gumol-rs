# Follow-up: static POPC reference precision

The supplemental POPC control failed componentwise force limits against the
OpenMM CPU reference at tolerance 1e-9. After observing that result, calculate
the same fixed Amber state using CPU at 1e-10 and the OpenMM Reference platform
at 1e-9. Compare both references and the two already recorded candidate force
arrays with the same componentwise bounds. Record all failures and timeouts;
use a 180-second limit for each reference. This follow-up investigates a
possible numerical precision floor; it does not amend the failed control or
validate pressure or membrane trajectories.
