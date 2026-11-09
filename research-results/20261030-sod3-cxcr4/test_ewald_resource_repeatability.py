"""Failure-path checks for the numerical resource follow-up parser."""
import unittest

from probe_revised_ewald_repeatability import values


class OutputParsing(unittest.TestCase):
    def test_complete_output(self):
        data = b'energy_kj_mol 1.0\n' + b'1.0 2.0 3.0\n' * 8273
        energy, forces = values(data, True)
        self.assertEqual(energy, 1.0)
        self.assertEqual(len(forces), 8273)

    def test_rejects_incomplete_nonfinite_and_wrong_label(self):
        rows = b'1.0 2.0 3.0\n' * 8273
        for data in (b'energy_kj_mol 1\n' + rows[:-12],
                     b'energy_kj_mol nan\n' + rows,
                     b'energy_kj_mol 1\n' + b'nan 2 3\n' + rows[12:],
                     b'wrong_label 1\n' + rows):
            with self.subTest(prefix=data[:20]):
                with self.assertRaises(ValueError):
                    values(data, True)


if __name__ == '__main__':
    unittest.main()
