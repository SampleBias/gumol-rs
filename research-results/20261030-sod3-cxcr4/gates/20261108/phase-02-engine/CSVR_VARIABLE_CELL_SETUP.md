# Combined CSVR reference setup correction

The first prospective run completed the first Gumol/GROMACS seed but its
validator stopped before calculating any comparison because it indexed a
Python list as a NumPy array. The temporary first-run files remain in
`/tmp/gumol-sync-csvr-prospective` subject to cleanup. The initial validator
was reconstructed from the three conversion edits as
`sync-csvr-first-validator.py.txt`; it was not hashed before correction, so
its byte identity cannot be independently confirmed. The validator now converts
the decoded reference rows to arrays before indexing. No scientific settings
or acceptance limits changed. The first seed's data was observed during this
setup, so it is not held out in the repeated run.
