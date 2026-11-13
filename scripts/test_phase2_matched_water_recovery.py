import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase2_matched_water_recovery as recovery


class WaterRecoveryTests(unittest.TestCase):
    def test_changed_or_missing_pinned_input_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'input'
            path.write_bytes(b'original')
            pins = {str(path): hashlib.sha256(b'original').hexdigest()}
            recovery.verify_pins(pins)
            path.write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError, 'pinned input differs'):
                recovery.verify_pins(pins)
            path.unlink()
            with self.assertRaisesRegex(ValueError, 'pinned input differs'):
                recovery.verify_pins(pins)

    def test_mismatched_settings_or_failed_native_are_not_reused(self):
        with tempfile.TemporaryDirectory() as directory:
            old = Path(directory)/'old'
            source = old/'1fs-1/pressure'
            source.mkdir(parents=True)
            (source/'settings.json').write_text(json.dumps({'timestep_fs': 1.0}))
            (source/'native-process.json').write_text(json.dumps({'exit_code': 1, 'wall_seconds': 10}))
            target = Path(directory)/'recovered'
            with patch.object(recovery, 'OLD', old):
                with self.assertRaisesRegex(ValueError, 'settings differ'):
                    recovery.recover_native(target, {'timestep_fs': 2.0}, 1, 1)
                with self.assertRaisesRegex(ValueError, 'did not complete successfully'):
                    recovery.recover_native(target, {'timestep_fs': 1.0}, 1, 1)
            self.assertFalse(target.exists())


if __name__ == '__main__':
    unittest.main()
