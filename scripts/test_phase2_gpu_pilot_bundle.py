import json
import contextlib
import io
import os
from pathlib import Path
import stat
import tempfile
import unittest

import phase2_gpu_pilot_bundle as bundle


class PilotBundleTests(unittest.TestCase):
    def test_verification_rejects_changed_content_and_path_escape(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            payload = root / 'input'
            payload.write_text('original')
            manifest = root / 'bundle-manifest.json'
            data = {'schema_version': 1, 'files': {'input': {'sha256': bundle.sha(payload), 'mode': 0o644}}}
            manifest.write_text(json.dumps(data))
            expected = bundle.sha(manifest)
            bundle.verify(root, expected)
            payload.write_text('changed')
            with self.assertRaises(ValueError):
                bundle.verify(root, expected)
            data['files'] = {'../escape': {'sha256': '0' * 64, 'mode': 0o644}}
            manifest.write_text(json.dumps(data))
            with self.assertRaises(ValueError):
                bundle.verify(root, bundle.sha(manifest))

    def test_materialize_restores_modes_but_rejects_changed_bytes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / 'transport'
            source.mkdir()
            payload = source / 'script'
            payload.write_text('unchanged')
            os.chmod(payload, 0o644)
            manifest = source / 'bundle-manifest.json'
            data = {'schema_version': 1, 'files': {'script': {'sha256': bundle.sha(payload), 'mode': 0o755}}}
            manifest.write_text(json.dumps(data))
            expected = bundle.sha(manifest)
            with self.assertRaises(ValueError):
                bundle.verify(source, expected)
            with contextlib.redirect_stdout(io.StringIO()):
                bundle.materialize(source, root / 'restored', expected)
            self.assertEqual(stat.S_IMODE((root / 'restored/script').stat().st_mode), 0o755)
            bundle.verify(root / 'restored', expected)
            payload.write_text('modified')
            with self.assertRaises(ValueError):
                bundle.materialize(source, root / 'rejected', expected)


if __name__ == '__main__':
    unittest.main()
