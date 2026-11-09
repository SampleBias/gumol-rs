# Full POPC high-precision G96 spacing follow-up

The first [12-decimal attempt](full-popc-gromacs-strain-precision-followup-20261109.json)
failed during GROMACS preprocessing: adjacent 15-column values lost their
separating whitespace when coordinates reached two digits. Preserve this
failed input and report. Repeat the identical high-precision protocol using
18-character coordinate and box fields, so each finite value is separated by
whitespace. Independently decode double-precision TRR positions and cell as
previously specified; require the same 2e-12 nm read-back limit. All
scientific settings, cutoff correction, bounds and resource limits are
unchanged.
