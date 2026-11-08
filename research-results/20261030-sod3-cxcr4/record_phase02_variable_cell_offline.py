#!/usr/bin/env python3
"""Record a smoke result for isolated variable-cell analysis."""
import json
from pathlib import Path
import tempfile
import variable_cell_offline as offline
import variable_cell_research as source


def main():
    parent=Path(tempfile.mkdtemp(prefix='gumol-variable-cell-analysis-evidence-'))
    attempt,analysis=parent/'source',parent/'analysis'
    source_pin=source.create(attempt)
    analysis_pin=offline.create(attempt,source_pin,analysis)
    detail=offline.verify(analysis,source_pin,analysis_pin)
    protocol=source.GATE/'VARIABLE_CELL_OFFLINE_V1_PROTOCOL.md'
    print(json.dumps({'schema_version':1,'status':'passed','analysis_directory':str(analysis),
                      'source_record_sha256':source_pin,'analysis_record_sha256':analysis_pin,
                      'source_record':json.loads((attempt/'record.json').read_bytes()),
                      'analysis_record':json.loads((analysis/'record.json').read_bytes()),
                      'verification':detail,
                      'protocol_sha256':source.sha(protocol.read_bytes()),
                      'evidence_script_sha256':source.sha(Path(__file__).read_bytes()),
                      'pin_origin':'self-derived for smoke test, not an independent attestation',
                      'limitations':'temporary synthetic geometry only; no Amber, lipid or membrane validation'},
                     indent=2,allow_nan=False))

if __name__=='__main__':
    main()
