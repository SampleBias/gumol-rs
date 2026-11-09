# Constraint degrees-of-freedom guard and trajectory regression

The experimental pressure/thermostat path uses `System::temperature`, but
does not itself select the system's temperature degrees of freedom. Reject a
thermostat step when the selected count exceeds `3N` minus active constraint
degrees, is zero, or is invalid. Record the configured selection as part of
the guarded state so changing it between steps invalidates the prototype.
Do not silently choose additional frozen or center-of-mass degrees of freedom.
Test rejection before position or velocity changes for Berendsen, bounded
Berendsen and CSVR; test accepted configured degrees and state-change
invalidation. This bound cannot prove that a lower selected count represents
the intended physical ensemble.

Rebuild the existing molecular-thermostat diagnostic and repeat all four
3,000-step cases with the original OpenMM comparison, values, limits and
settings in [the original protocol](MOLECULAR_THERMOSTAT_LONG_PROTOCOL.md).
The fixture already explicitly removes the three active constraints; no
physical step or comparison limit is changed. Preserve the original result
and source. This confirms that the guard does not alter those cases, not that
the previously tested configurations are independent or representative of a
membrane or production NPT ensemble.
