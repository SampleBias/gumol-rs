#!/usr/bin/env python3
"""Retest molecular thermostat trajectories after removing duplicate virial work."""
import validate_molecular_thermostat_long as validation

validation.PROTOCOL = validation.GATE/'MOLECULAR_VIRIAL_EFFICIENCY_PROTOCOL.md'
validation.REPORT = validation.GATE/'molecular-thermostat-virial-efficiency.json'

if __name__ == '__main__':
    validation.main()
