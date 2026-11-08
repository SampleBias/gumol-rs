#!/usr/bin/env python3
"""Record a bounded variable-cell workflow smoke result without saving trajectories."""
import json
from pathlib import Path
import tempfile
import variable_cell_research as research


def main():
    parent = Path(tempfile.mkdtemp(prefix='gumol-variable-cell-evidence-'))
    directory = parent/'capture'
    pin = research.create(directory)
    checked = research.verify(directory, pin)
    record = json.loads((directory/'record.json').read_bytes())
    result = {'schema_version':1, 'status':'passed', 'capture_directory':str(directory),
              'record_sha256':pin, 'record':record, 'verification':checked,
              'pin_origin':'derived by this smoke test, not an independent attestation',
              'limitation':'temporary files may disappear; not a production or membrane result'}
    print(json.dumps(result, indent=2, allow_nan=False))

if __name__ == '__main__':
    main()
