# Controlled cell scaling: constraint images and impulse traces

**Result: targeted development checks pass; pressure coupling remains open.**
The [initial x-axis test](cell-scale-image-initial.json) failed for both
isotropic and semi-isotropic scaling: equivalent periodic images diverged by
up to 0.0582 Å and 0.0359 Å/fs. The original example, validator and constraint
source are archived alongside that result. Old constraint directions had been
imaged with the new cell after scaling.

The [repair protocol](CELL_SCALE_IMAGE_REPAIR_PROTOCOL.md) specifies using the
saved old cell for old SHAKE and SETTLE directions and the current cell for
trial geometry. The repeated [x](cell-scale-image-x-reference.json) test and
held-out [y](cell-scale-image-y-reference.json) and
[z](cell-scale-image-z-reference.json) tests pass for both barostats. Across
these tests, maximum image-equivalent position and velocity discrepancies are
`7.11e-15 Å` and `3.53e-15 Å/fs`. These are force-free synthetic dimers with
exaggerated scaling, not a validation of pressure coupling.
The image and trace checks were rerun after adding the synchronized prototype;
the prior records are retained with `pre-sync` in their names.

The independent NumPy [three-site reference](cell-scale-settle-reference.json)
uses a prescribed anisotropic scale and both hydrogen images. A deliberately
incorrect old-direction calculation differs by `1.82e-7 Å` for one image,
exceeding the predeclared `1e-8 Å` bound. The first reference-generation setup
mistakenly demanded that both images detect the control; that assertion was
corrected to require at least one detection before the reference was generated,
without changing fixtures, equations or limits. The second image happens not
to detect this control.

The [trace protocol](BAROSTAT_IMPULSE_TRACE_PROTOCOL.md) adds opt-in
observations of actual pressure feedback, its half-step state, applied and
next cell scales, and separate constraint impulses. It does not add constraint
virial to pressure. The [recorded validation](cell-scale-trace-validation.json)
passes the independent position, velocity and impulse bounds, verifies that
tracing does not change trajectories, and tests ambiguous images, structural
changes and failed-step invalidation. Maximum errors were `7.11e-15 Å`,
`6.01e-13 Å/fs` and `8.96e-9 kJ/mol`. One intentional invalid-step panic is
caught by the test. This trace is an in-memory diagnostic, not durable or
authenticated provenance; the structural fingerprint does not establish
force-field identity. Its impulses are not a verified barostat pressure.
