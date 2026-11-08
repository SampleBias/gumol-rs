# Variable-cell Amber setup observations

The first controlled end-to-end attempt used one C–H dimer and failed during
the experimental thermostat step. Seeded velocity initialization removes the
system's translation and rotation; after the dimer's bond velocity is
constrained, the remaining kinetic energy was effectively zero. The run
record was marked failed and no capture was published. The error initially
omitted the barostat's reason; it was changed to preserve the actual
`experimental thermostat requires a finite positive temperature` message.

The positive integration fixture was changed prospectively to two separate
constrained dimers, retaining a boundary-straddling bond, so initialized
relative molecular motion survives the projection. The degenerate single-dimer
case remains a failure regression. This correction does not establish that the
initialization generates a canonical constrained distribution or alter the
experimental pressure settings.
