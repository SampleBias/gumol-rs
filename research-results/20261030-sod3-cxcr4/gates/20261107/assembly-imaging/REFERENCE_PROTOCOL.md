# Multicomponent reference protocol

Declared before running the independent comparison. Use the deterministic
orthorhombic cases in `fixtures/assembly_imaging_reference.json`; there are no
random seeds and all distances are in Å. Each listed component has two atoms
with one bond. Nonmember components are spectators. These artificial systems
do not model an actual protein assembly or validate a force field.

The independent Python/NumPy oracle must not call Gumol geometry functions. It
enumerates the 27 Cartesian images of each component's bonded atom, retaining
the unique image within the declared bond bound. It then keeps the root fixed
and exhaustively enumerates the Cartesian product of 27 whole-component image
translations for each other member. For each candidate assembly it evaluates
all explicit link distances directly in Cartesian coordinates. Accept exactly
one candidate; reject zero or multiple candidates. The fixture is deliberately
limited to four members, wrapped coordinates in one 20 Å cube and cases whose
correct candidate, when one exists, is in that finite enumeration. This is not
a proof that the finite search suffices for arbitrary connected graphs.

Compare the Rust implementation's acceptance/rejection to the oracle and the
declared case outcome; for accepted cases compare every atom's coordinates
(including untouched spectators), link vectors and mass-weighted assembly Rg.
Require absolute differences no larger than `1e-9` Å for Cartesian positions
and link vectors and `1e-8` Å for Rg, as specified in the earlier assembly
diagnostic. Reject non-finite outputs, unexpected case counts, inconsistent
or missing results, and a modified source system. Use a `1e-10` Å exclusion
margin when the oracle tests strict bond and link bounds; the fixture does not
place an otherwise acceptable value within that margin. Half-cell tie and
bound cases are expected to be rejected.

Record fixture, protocol, reference script, Rust example and relevant source
hashes; Rust, Python and NumPy versions; revision and dirty-tree state;
per-case outcomes and maximum differences. This is an independent algorithmic
comparison, not a separate MD engine, a periodic SASA check, a continuous
trajectory, or evidence that a chosen link represents a real biological
interface. GROMACS and representative multicomponent comparisons remain open.
