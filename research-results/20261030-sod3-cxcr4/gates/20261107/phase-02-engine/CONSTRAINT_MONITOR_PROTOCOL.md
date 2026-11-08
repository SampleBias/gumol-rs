# Prospective per-step constraint-distance guard

The approved Phase 1 engineering screen requires every constrained distance to
remain within `1e-4` relative error of its positive target at each completed
step. Add a check of every SHAKE bond and every three-site water distance from
the in-memory coordinates immediately after position projection. The current
supported constrained integrators do not subsequently change positions in
that step; velocity projection occurs later. Apply the same check during initial
projection. Reject non-finite values, non-positive targets and errors greater
than `1e-4`. The existing integrator interface signals projection failure by
panic; the controlled diagnostic session already converts that to an invalid
session. This check must not be described as a complete run-recovery contract.

Test manually constructed bond and three-site cases with errors on both sides
of the threshold, non-finite coordinates and targets, and an orthorhombic
periodic boundary. Independently calculate reference distances from the
specified positions; require relative-error calculations to agree to `1e-12`.
Exercise the check after position projection in the existing constrained MD
tests and keep the constraint-pressure gate closed. This is a runtime geometry
guard, not proof of correct forces, pressure, thermodynamics or a water model.
