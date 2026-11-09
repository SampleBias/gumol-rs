# XML-to-Amber mass-preserving follow-up

The [original protocol](VILLIN_XML_AMBER_INDEPENDENT_PROTOCOL.md) stopped
before force evaluation: ParmEd's topology-to-structure conversion retained
element-derived masses instead of the OpenMM system's assigned masses. The
largest difference was 0.0055 dalton for methionine sulfur. Preserve that
failure and repeat preparation after explicitly copying each independently
constructed OpenMM system particle mass into the corresponding ParmEd atom
before Amber export. The existing atom order, names, charge and mass checks
and all energy/force, convergence, sensitivity and resource limits are
unchanged. This is a targeted correction to preparation, not evidence that
any force-field conversion is automatically safe.

The first mass-preserving attempt passed the atom checks but stopped before
evaluation because the runner supplied the Ewald tolerance as a string. The
retained report records that harness error. Parse the tolerance as a number
and repeat the same settings and comparisons without changing the limits.
