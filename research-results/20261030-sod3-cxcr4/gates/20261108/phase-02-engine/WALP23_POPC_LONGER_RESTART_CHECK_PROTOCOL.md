# Read-back check of the longer cleanup restart

Apply the [same serialized restart checks](WALP23_POPC_RESTART_CHECK_PROTOCOL.md)
to the separately recorded 75-iteration follow-up, using its own topology and
coordinate hashes and report. Preserve the earlier read-back result. This
checks only the serialized coordinates, cell and constrained geometry; it does
not establish minimizer convergence or a physical membrane.
