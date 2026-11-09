# Check the serialized exploratory preparation restart

Read the candidate Amber coordinates and the same topology identified by the
successful bounded preparation report. Recreate the same hydrogen-bond and
rigid-water constraint list without a simulation context. Require the pinned
topology and restart hashes, finite coordinates and cell, 30,976 atoms, the
original orthorhombic cell, 19,758 constraints and a maximum relative
constraint-distance error at most 1e-4 after serialization. Record the result.
This validates serialization of the coarse constraint check only; it does not
establish minimizer convergence, dynamics or membrane equilibration.
