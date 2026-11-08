import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import variable_cell_offline as offline
import variable_cell_research as research

class VariableCellOfflineTests(unittest.TestCase):
    def test_real_isolated_analysis_and_tamper_controls(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)
            original=base/'run'
            source_pin=research.create(original)
            analysis=base/'analysis'
            analysis_pin=offline.create(original,source_pin,analysis)
            result=offline.verify(analysis,source_pin,analysis_pin)
            self.assertEqual(result['frame_count'],100)
            self.assertNotEqual(result['first_area_angstrom2'],result['last_area_angstrom2'])
            for a,b in [('0'*64,analysis_pin),(source_pin,'0'*64),('',analysis_pin)]:
                with self.assertRaises(ValueError):
                    offline.verify(analysis,a,b)
            for path in (analysis/'record.json',analysis/'area.json',analysis/'source'/'trajectory.trr',analysis/'source'/'trace.json',analysis/'source'/'record.json'):
                saved=path.read_bytes()
                path.write_bytes(saved+b' ')
                with self.assertRaises(ValueError):
                    offline.verify(analysis,source_pin,analysis_pin)
                path.write_bytes(saved)
            # Republishing a modified result with a recomputed analysis pin cannot
            # hide disagreement with the independently decoded trajectory.
            area=analysis/'area.json'
            saved_area=area.read_bytes()
            changed=json.loads(saved_area)
            changed['frames'][1]['area_angstrom2'] += 1
            altered=offline.dump(changed)
            area.write_bytes(altered)
            record=analysis/'record.json'
            saved_record=record.read_bytes()
            changed_record=json.loads(saved_record)
            changed_record['result']={'path':'area.json','size':len(altered),'sha256':research.sha(altered)}
            changed_bytes=offline.dump(changed_record)
            record.write_bytes(changed_bytes)
            with self.assertRaisesRegex(ValueError,'does not match trajectory'):
                offline.verify(analysis,source_pin,research.sha(changed_bytes))
            area.write_bytes(saved_area)
            record.write_bytes(saved_record)
            self.assertEqual(offline.verify(analysis,source_pin,analysis_pin),result)
            # The verified snapshot remains usable without the original source.
            (original/'trajectory.trr').unlink()
            self.assertEqual(offline.verify(analysis,source_pin,analysis_pin),result)

    def test_rejects_unsupported_source_and_nested_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)
            original=base/'run'
            pin=research.create(original)
            with self.assertRaises(ValueError):
                offline.create(original,pin,original/'nested')
            unsupported=base/'legacy'
            unsupported.mkdir()
            (unsupported/'record.json').write_text('{"schema_version":1,"kind":"smoke"}')
            with self.assertRaises(ValueError):
                offline.create(unsupported,'0'*64,base/'output')
            self.assertFalse((base/'output').exists())

    def test_failure_before_publication_leaves_no_completed_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)
            original=base/'run'
            pin=research.create(original)
            target=base/'analysis'
            with patch.object(offline,'analyze',side_effect=ValueError('injected')):
                with self.assertRaisesRegex(ValueError,'injected'):
                    offline.create(original,pin,target)
            self.assertFalse((target/'record.json').exists())
            with self.assertRaises(FileExistsError):
                offline.create(original,pin,target)

    def test_sync_failure_after_record_link_leaves_verifiable_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp)
            original=base/'run'
            pin=research.create(original)
            target=base/'analysis'
            sync=offline.sync_directory
            def fail_output_sync(path):
                if path == target:
                    raise OSError('injected directory sync failure')
                return sync(path)
            with patch.object(offline,'sync_directory',side_effect=fail_output_sync):
                with self.assertRaisesRegex(OSError,'injected directory sync failure'):
                    offline.create(original,pin,target)
            record=target/'record.json'
            self.assertTrue(record.exists())
            self.assertEqual(offline.verify(target,pin,research.sha(record.read_bytes()))['frame_count'],100)

if __name__=='__main__':
    unittest.main()
