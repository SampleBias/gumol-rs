from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import phase2_recovered_water_handoff as recovery_handoff


class RecoveredHandoffTests(unittest.TestCase):
    def test_finalizer_uses_recovered_paths(self):
        module = recovery_handoff
        with patch.object(sys, 'argv', ['wrapper', 'finalizer']), \
                patch.object(module.finalizer, 'RUN'), patch.object(module.finalizer, 'REPORT'), \
                patch.object(module.pilot, 'WATER'), patch.object(module.pilot, 'FINAL_REPORT'), \
                patch.object(module.finalizer, 'main', return_value=0) as main:
            self.assertEqual(module.main(), 0)
            self.assertEqual(module.finalizer.RUN, module.recovery.RUN)
            self.assertEqual(module.finalizer.REPORT, module.recovery.REPORT)
            main.assert_called_once()

    def test_handoff_routes_pilots_through_recovery_wrapper(self):
        module = recovery_handoff
        output = Path('/tmp/example-handoff')
        calls = []
        def execute(command, directory, name, timeout, env):
            calls.append((command, directory, name, timeout, env))
        def handoff_main():
            module.handoff.execute(['original'], output, 'pilots', 5, {})
            return 0
        with patch.object(sys, 'argv', ['wrapper', 'handoff', '--output', str(output)]), \
                patch.object(module.pilot, 'WATER'), patch.object(module.pilot, 'FINAL_REPORT'), \
                patch.object(module.handoff, 'execute', side_effect=execute), \
                patch.object(module.handoff, 'main', side_effect=handoff_main):
            self.assertEqual(module.main(), 0)
        self.assertEqual(calls[0][0][2:], ['pilot', '--output', str(output/'membrane-pilots')])
        self.assertEqual(calls[0][2], 'pilots')


if __name__ == '__main__':
    unittest.main()
