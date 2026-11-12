"""Tests for phase-space handoff into the GROMACS dynamics comparison."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2_compare_popc_short_dynamics import g96_velocities, write_g96
from phase2_popc_continuation import series
from phase2_popc_reference_geometry_audit import frame


class PhaseSpaceHandoffTests(unittest.TestCase):
    def test_g96_round_trip_preserves_positions_velocities_and_box(self):
        n=32512
        q=np.zeros((n,3))
        v=np.zeros((n,3))
        q[0]=[-0.123456789,2.0,3.0]
        v[-1]=[1.234567891,-0.25,0.125]
        box=np.array([6.1,6.2,7.9])
        with tempfile.TemporaryDirectory() as directory:
            original=Path(directory)/'source.g96'
            target=Path(directory)/'phase-space.g96'
            records=[f'{1:5d} {"WAT":5s} {"H":5s} {i+1:6d}' for i in range(n)]
            original.write_text('TITLE\nfixture\nEND\nPOSITION\n'
                                +'\n'.join(s+'    0.000000000    0.000000000    0.000000000' for s in records)
                                +'\nEND\nBOX\n 6.1 6.2 7.9\nEND\n')
            write_g96(original,q,v,box,target)
            actual,_,cell=frame(target)
            np.testing.assert_allclose(actual,q,atol=1e-9)
            np.testing.assert_allclose(g96_velocities(target),v,atol=1e-9)
            np.testing.assert_allclose(cell,box,atol=1e-9)
            self.assertNotIn('VELOCITY',original.read_text())

    def test_sampled_series_checks_time_and_atom_count(self):
        with tempfile.TemporaryDirectory() as directory:
            trajectory=Path(directory)/'values.xvg'
            values=np.zeros((2,1+3*32512))
            values[:,0]=[0,.01]
            np.savetxt(trajectory,values)
            self.assertEqual(series(trajectory,10,10).shape,(2,32512,3))
            values[1,0]=.009
            np.savetxt(trajectory,values)
            with self.assertRaises(ValueError):
                series(trajectory,10,10)


if __name__=='__main__':
    unittest.main()
