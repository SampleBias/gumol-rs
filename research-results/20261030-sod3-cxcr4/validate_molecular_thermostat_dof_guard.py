#!/usr/bin/env python3
"""Repeat the pinned long synthetic comparison after the thermostat guard."""
import validate_molecular_thermostat_long as validation

validation.PROTOCOL = validation.GATE/'MOLECULAR_THERMOSTAT_DOF_GUARD_PROTOCOL.md'
validation.REPORT = validation.GATE/'molecular-thermostat-dof-guard.json'

if __name__ == '__main__':
    validation.main()
