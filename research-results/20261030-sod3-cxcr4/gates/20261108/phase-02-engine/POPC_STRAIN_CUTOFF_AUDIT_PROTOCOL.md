# POPC affine-strain cutoff audit

After an exploratory count suggested crossings at strain `5e-5`, audit the
retained 13061 POPC snapshot for symmetric diagonal affine strains `1e-4` and
`5e-5` about each axis. Use the 10 Å cutoff, original orthorhombic minimum
image and affine scaling of both coordinates and cell. Count every atom pair
whose membership inside the cutoff differs between the plus and minus states;
also count pairs that are ordinary nonbonded interactions with nonzero charge
product or Lennard-Jones epsilon product, excluding the explicit exception
pairs obtained from the Amber topology. Record the nearest pair's absolute
cutoff distance, per-axis counts, fixture and program hashes, and the
reference environment. Compare the vectorized crossing predicate against a
separate scalar calculation for an explicit prefix of 50 atoms.

The `5e-5` all-pair check is a retrospective reproduction of the exploratory
observation; the additional step and interaction-aware classification are
follow-up checks, not an independent system. A crossing flags that a central
energy derivative may include a cutoff discontinuity; it does not measure the
energy jump, prove that a particular reported virial is wrong, or establish
that all finite-strain methods are unusable. Exceptions are identified from
the same Amber input and are not an independent force-field validation.
