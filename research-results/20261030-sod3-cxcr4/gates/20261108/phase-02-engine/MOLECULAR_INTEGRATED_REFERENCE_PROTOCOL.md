# Integrated-reference follow-up for molecular scaling

The original 1,000-step molecular trajectory comparison failed. Its reference
used standalone OpenMM `Context.applyConstraints` on each trial drift and a
binary32-rounded target; this does not reproduce the integrated position
projection used by the actual Gumol step. The matched
[stage investigation](molecular-drift-stage.json) compared both OpenMM
projection routes using the candidate's exact 0.109 nm target; retain those
measurements and the original failure.

Repeat the same four 1,000-step cases and original tolerances using OpenMM
Reference `CustomIntegrator` integrated position constraints for the first
kick/drift/projection, NumPy molecular-centroid cell scaling, and a second
OpenMM `CustomIntegrator` for the final kick/velocity projection. The two
integrators share one `CompoundIntegrator`/context; each substep increments
the OpenMM context clock, which is not used by this time-independent force
fixture. Set the exact 0.109 nm constraint target in both engines. Continue
using OpenMM's anisotropic molecular pressure calculation for feedback, and
require the same settings, geometry, per-step limits, sensitivity controls
and source hashes as the [original protocol](MOLECULAR_BAROSTAT_CANDIDATE_PROTOCOL.md).
Write a new report and never overwrite the failed trajectory.

This changes the reference construction after an observed failure and is a
diagnostic follow-up, not an untouched confirmatory study or a validation of
thermostat integration, production NPT sampling, GPU or membrane behavior.
