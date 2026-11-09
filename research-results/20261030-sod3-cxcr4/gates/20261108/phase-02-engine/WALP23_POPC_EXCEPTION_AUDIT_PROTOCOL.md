# Failed WALP23/POPC exception audit diagnosis

The first exploratory assembly failed its strict retained-exception parameter
comparison. Before modifying the preparation, independently reconstruct the
retained atom mapping from source and assembled coordinate files, requiring
unique exact coordinates. Compare all matching OpenMM exception charge
products, sigmas and epsilons separately. Classify changed sigma values by
whether either source or assembled epsilon is nonzero, and classify all charge
and epsilon changes independently. Record maximum errors and affected pairs.
This diagnostic does not accept or use the failed assembled topology.
