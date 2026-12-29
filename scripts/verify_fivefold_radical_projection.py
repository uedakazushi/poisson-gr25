#!/usr/bin/env python3
"""The radical projection on the odd symplectic Grassmannian, over Q."""

from itertools import combinations_with_replacement
import sympy as S
from verify_fivefold_fixed_001_rankone import chart, D, R, E, display
from verify_fivefold_plane_pivots import bracket2, raw
from verify_fivefold_quintic_local import span, F, L

KEYS = [26, 27, 29, 30, 32, 34, 46, 48, 50, 53, 101, 103, 105, 108, 122]
BASIS = [{j: F(1)} for j in KEYS] + [{51: F(1), 83: F(2), 94: F(-1)}]
SAMPLE = list(map(F, [-47, 19, "41/2", -17, -37, -3, -23, -43,
                      -2, "-45/4", "-5/4", -31, -11, -13, -7, "29/4"]))
# Each triple (i,j,v) contributes v*y_i*E_j.
TABLE = [[[0, 1, 1], [0, 22, -2], [1, 23, -2], [2, 25, -2], [2, 28, -2], [3, 3, -1], [4, 5, -1],
  [4, 31, -2], [5, 33, -2], [6, 12, -1], [6, 40, -2], [7, 14, -1], [7, 42, -2], [7, 47, -2],
  [8, 44, -2], [8, 49, -2], [9, 19, 1], [9, 52, -2], [10, 62, 1], [10, 95, -2], [11, 64, 1],
  [11, 97, -2], [11, 102, -2], [12, 99, -2], [12, 104, -2], [13, 69, -1], [13, 107, -2],
  [14, 85, -1], [14, 118, -2], [14, 121, -2], [15, 19, -1], [15, 45, -3], [15, 52, -1],
  [15, 62, -1], [15, 77, -3], [15, 82, -3], [15, 93, 3], [15, 95, -1]],
 [[0, 11, 2], [0, 21, -1], [1, 12, 2], [2, 14, 2], [3, 15, 2], [3, 23, 1], [4, 17, 2],
  [4, 25, 1], [5, 19, 2], [6, 37, -1], [7, 39, -1], [9, 44, 1], [10, 81, 2], [10, 92, -1],
  [11, 51, -1], [12, 85, 2], [13, 88, 2], [13, 99, 1], [14, 115, -1], [15, 49, 1],
  [15, 74, -3], [15, 81, -5], [15, 92, 1], [15, 112, -3]],
 [[0, 47, 1], [0, 91, 1], [1, 49, 1], [1, 92, 1], [2, 83, 2], [3, 52, 1], [3, 95, 1],
  [4, 54, -1], [4, 97, 1], [5, 55, -1], [5, 99, 1], [6, 111, -1], [7, 113, -1], [8, 115, -1],
  [9, 118, -1], [10, 121, -1], [11, 123, 1], [12, 124, 1], [13, 125, 1], [15, 85, -2],
  [15, 116, -3]],
 [[0, 28, 1], [0, 61, 2], [1, 62, 2], [2, 64, 2], [3, 33, -1], [3, 65, 2], [4, 35, 1],
  [4, 67, 2], [5, 69, 2], [6, 49, -1], [6, 81, 2], [7, 51, 1], [7, 83, 2], [8, 85, 2],
  [9, 55, -1], [9, 88, 2], [10, 104, -1], [11, 106, 1], [13, 110, -1], [14, 124, -1],
  [15, 55, 1], [15, 86, 3], [15, 88, -5], [15, 99, -1], [15, 119, -3]]]


def linear(forms, coeffs=SAMPLE):
    result = {}
    for value, col in zip(coeffs, forms):
        L.accumulate(result, col, value)
    return result


def verify():
    mat = S.Matrix.hstack(*[display(e) for e in E])
    for col in BASIS:
        V = mat*S.Matrix([S.Rational(str(col.get(i, 0))) for i in range(126)])
        assert not any(V.diff(D)) and not any(V[i] for i in [0, 1, 3, 4, 6, 8])

    # Kernel of wedge by the Euler field and by a translation respectively.
    for x, y, expected in [(D, R, 106), (1, 0, 103)]:
        def rows(indices):
            return mat.extract(indices, range(126))
        W = rows([0, 1, 4]).col_join(x*rows([3, 6, 8])-y*rows([2, 5, 7]))
        coeffs = []
        for row in W.tolist():
            data = [dict(S.Poly(z, *chart).terms()) for z in row]
            coeffs.extend([[f.get(m, 0) for f in data]
                           for m in set().union(*(set(f) for f in data))])
        assert S.Matrix(coeffs).to_DM().rank() == expected
    assert any(list(mat[:, j]) == [0, 0, D**3, D**2*R, 0, D**2*R, D*R**2,
                                   D*R**2, R**3, 0] for j in range(126))

    extras = []
    for table in TABLE:
        W = [{} for _ in BASIS]
        for i, j, v in table:
            W[i][j] = F(v)
        for i, j in combinations_with_replacement(range(16), 2):
            assert not linear([bracket2(BASIS[i], W[j]), bracket2(BASIS[j], W[i])],
                              [F(1), F(1)])
        extras.append(linear(W))
    q = linear(BASIS)
    assert not bracket2(q, q)
    J = [bracket2(q, {i: F(1)}) for i in range(126)]
    G = raw(q)
    obs = [bracket2(x, y) for x, y in combinations_with_replacement(extras, 2)]
    stats = tuple(len(span(M)) for M in [G, G+[q], G+BASIS, G+BASIS+extras, J, J+obs])
    assert stats == (14, 15, 19, 23, 103, 113)
    print("radical projection", stats)


if __name__ == "__main__":
    verify()
