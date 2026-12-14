"""Jacobi and vertical Pfaffian polars in all 126 fivefold directions.

The rows are symmetric bilinear forms. For the two Pfaffians we take
P(x+y)-P(x)-P(y), so contraction with a point gives the true differential.
"""

import numpy as np

import verify_fivefold_qstar_extremes as E
from verify_fivefold_qstar_omega18 import P
from verify_fivefold_qstar_six_rays import S


def vertical(basis):
    rows = {}
    for i in range(126):
        for j in range(i, 126):
            for ell in (3, 4):
                values = {}
                for a, b, c, sign in [(0, 1, 2, 1), (0, 2, 1, -1), (1, 2, 0, 1)]:
                    for u, v in [(i, j), (j, i)]:
                        product = P.mul(
                            P.entry(basis[u], a, b), P.entry(basis[v], c, ell)
                        )
                        values = P.add(values, product, sign)
                for monomial, coefficient in values.items():
                    key = (ell, monomial)
                    if key not in rows:
                        rows[key] = np.zeros((126, 126), np.uint8)
                    rows[key][i, j] = rows[key][j, i] = S.residue(coefficient)
    result = np.stack([rows[key] for key in sorted(rows)])
    assert result.shape == (718, 126, 126)
    return result


def augmented(model):
    full = np.concatenate([E.raw(model), vertical(model["E"])], axis=0)
    assert full.shape == (2260, 126, 126)
    selected = E.submat(full)
    assert len(selected) == 780
    return full[selected].astype(np.float32)
