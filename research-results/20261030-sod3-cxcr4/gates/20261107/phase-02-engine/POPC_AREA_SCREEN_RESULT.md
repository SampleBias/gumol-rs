# POPC area numeric-screen preparation

**Result: synthetic arithmetic and input-validation tests pass; no membrane
simulation or physical membrane gate has been completed.**

The [screen protocol](POPC_AREA_SCREEN_PROTOCOL.md) implements the approved
planning calculation for a symmetric pure POPC bilayer at 303.15 K: projected
area per lipid, five replica means and their 95% Student-t interval, and the
60–73 Å²/lipid band with maximum 2 Å²/lipid interval half-width. The
[standalone script](../../../screen_popc_area.py) reads caller-supplied cell
vectors and metadata. It requires five distinct IDs and seeds, equal declared
leaflet counts and at least 50 ns of evenly spaced analyzed frames per replica.
It reports the input hash and explicitly leaves the study gate unevaluated.

The [validation record](popc-area-screen-validation.json) pins the code,
protocol and approved planning documents. Five synthetic tests cover square
and skewed cells, the t-interval, failed numeric bands, malformed data,
duplicate identities, missing duration and CLI input hashing. No trajectory
was generated or inspected by this screen. Supplied values, equilibration,
replica independence, hydration, topology, membrane thickness and WALP23 are
not verified; a numeric pass is not a membrane or study-readiness pass. The
250 ns benchmark has not been launched.
