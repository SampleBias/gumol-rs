# Amber Ewald fixture: initial setup failure

The first attempted execution stopped before a reference comparison. The
two-atom Amber coordinate file contained coordinates followed immediately by
six box values. Gumol's parser interpreted the six trailing values as two
velocities, leaving the cell infinite; its Ewald initialization then panicked
with `Ewald is not defined with infinite unit cell`. There was no force or
energy comparison from this attempt. The failed attempt's command log remains
in the temporary host directory `/tmp/gumol-phase2-ewald-first` while present.

For two atoms, six values have an ambiguous interpretation in this parser. The
fixture writer was corrected to include six explicit zero velocities followed
by the same six box values. No physical coordinates, charges, solver settings,
comparison limits or negative control were changed. A regression test checks
the generated file's velocity and box sections. This setup correction is not
evidence that all real-world ambiguous restart files can be interpreted.
