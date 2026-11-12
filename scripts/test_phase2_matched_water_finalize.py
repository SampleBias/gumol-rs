"""Checks that final reports preserve both unresolved and failed outcomes."""
import unittest

from phase2_matched_water_finalize import render


class MatchedWaterFinalizeTests(unittest.TestCase):
    def test_incomplete_case_is_reported_without_invented_metrics(self):
        report = render({'status': 'failed_or_incomplete', 'error': 'worker timed out',
                         'cases': [{'timestep_fs': 1, 'replica': 2, 'status': 'failed_or_incomplete'}]},
                        'abc', 0)
        self.assertIn('failed_or_incomplete', report)
        self.assertIn('worker timed out', report)
        self.assertIn('not available', report)
        self.assertNotIn('engineering_screen_passed', report)

    def test_unresolved_statistical_screen_is_visible(self):
        result = {'status': 'matched_water_ensemble_unresolved', 'cases': [],
                  'ensemble_assessment': {'1': {'metrics': {'volume_nm3': {
                      'status': 'unresolved', 'difference': .1, 'interval': [-.2, .4],
                      'margin': .3, 'ess_met': True, 'stationarity_screen_met': False}}}}}
        report = render(result, 'abc', 3)
        self.assertIn('matched_water_ensemble_unresolved', report)
        self.assertIn('volume_nm3', report)
        self.assertIn('[-0.2, 0.4]', report)
        self.assertIn('| met | unresolved |', report)


if __name__ == '__main__':
    unittest.main()
