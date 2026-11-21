"""Compare selected quadrature derivatives with PySCF's analytic metal-grid response."""

import json

import numpy as np


def compare():
    from pyscf import dft, gto, __version__
    from pyscf.grad.rks import grids_response_cc
    from metal_grid_response import selected_grid_response

    mol = gto.M(atom="Cu 0 0 0; Zn 3.1 .2 .1; O 1.6 1.1 0; H 1.5 1.9 .2; H 2.4 1.0 -.2",
                basis="def2-svp", charge=3, spin=0, verbose=0)
    grid = dft.gen_grid.Grids(mol)
    grid.level = 2
    indices = [0, 1]
    exact = list(grids_response_cc(grid))
    summaries = {}
    for step in (1.e-4, 5.e-5):
        errors, relative = [], []
        for (xyz, weights, deriv), (xyz0, weights0, deriv0) in zip(selected_grid_response(grid, indices, step), exact, strict=True):
            np.testing.assert_allclose(xyz, xyz0, rtol=0, atol=1.e-12)
            np.testing.assert_allclose(weights, weights0, rtol=1.e-10, atol=1.e-12)
            diff = deriv[indices]-deriv0[indices]
            errors.append(float(np.abs(diff).max()))
            relative.append(float(np.linalg.norm(diff)/np.linalg.norm(deriv0[indices])))
        if max(relative)>1.e-7:
            raise ValueError("selected quadrature-weight derivatives differ from analytic derivatives")
        summaries[str(step)] = {"max_abs_weight_derivative_error":max(errors), "max_relative_L2":max(relative)}
    return {"pyscf":__version__, "grid_level":2, "selected":["Cu","Zn"], "steps_bohr":summaries}


if __name__=="__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
