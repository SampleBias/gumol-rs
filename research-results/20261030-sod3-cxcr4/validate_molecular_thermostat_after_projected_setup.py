#!/usr/bin/env python3
"""Retest the original setup after adding opt-in projected-temperature setup."""
import validate_molecular_thermostat_long as validation

validation.PROTOCOL = validation.GATE/'POPC_GPU_PROJECTED_TEMPERATURE_PROTOCOL.md'
validation.REPORT = validation.GATE/'molecular-thermostat-after-projected-setup.json'

if __name__ == '__main__':
    validation.main()
