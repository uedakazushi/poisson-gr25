#!/usr/bin/env python3
"""One-dimensional rank-two stabilizer on the horizontal quadric of plane 20."""

from itertools import combinations

import sympy as S

from verify_fivefold_fixed_001_finite import (
    ad, b, c, d, P, W, coord, pol, pairs, sp, bracket, h, k,
)
from verify_fivefold_fixed_001_secant import (
    field, wedge, idx, chart, D, R, bivector, E, F,
)
from verify_fivefold_nonvertical_e5 import V, bracket as schouten
from verify_intrinsic_orbit_action import lie_action


def kernel():
    variables = S.symbols("x1:19")
    x = (None,)+variables
    y = S.zeros(50, 1)
    for ij, val in {
        (0, 1): x[16], (0, 2): -x[7]+2*x[9], (0, 3): x[6], (0, 4): x[17],
        (0, 5): -x[12], (0, 6): x[7], (0, 7): -x[2], (0, 8): -2*x[1],
        (1, 2): x[8], (1, 3): x[9], (1, 4): x[18],
        (1, 5): (-x[11]+x[14])/2, (1, 6): x[10], (1, 7): 2*x[3],
        (1, 9): 2*x[1], (2, 3): -x[1], (2, 4): x[11], (2, 5): -x[3],
        (3, 4): x[12], (3, 5): x[2]/2, (3, 6): x[1], (4, 5): x[13],
        (4, 6): x[14], (4, 8): -2*x[3], (4, 9): x[2], (5, 6): x[3],
    }.items():
        y[pairs.index(ij)] = val
    y[45], y[46], y[47] = x[15], x[4], x[5]
    M = y.jacobian(variables)
    op = ad(c)[0]
    assert M.rank() == 18 and op.rank() == 32 and not any(op*M)
    assert ad(h+k)[0]*M == M*S.diag(*([0]*5+[2]*10+[4]*3))
    hv = ad(h)[0]
    assert hv*M == M*S.diag(1, 0, -1, 1, -1, 3, 2, 1, 2, 1, 0, 1, -1, 0, 1, 3, 2, 1)
    X = P*y[:45, :]
    assert X[2] == -3*x[2]/2 and X[6] == 3*x[2]/2
    assert not any(X[i] for i in [3, 5, 7, 8, 9])
    U = M.gauss_jordan_solve(ad(b)[0]*y)[0]
    T = M.gauss_jordan_solve(ad(d)[0]*y)[0]
    assert (U[5], U[14], T[5], T[14]) == (0, x[4], -4*x[1], -x[5])
    v, eq = pol(M)
    assert tuple(v) == variables
    return x, M, U, T, eq


def check_ideal(x, M, U, T, eq):
    def ideal(sub, extra=(), select=False):
        vs = [w for w in x[1:] if w not in sub]
        fs = [f.xreplace(sub) for f in eq if not select or f.free_symbols <= set(x[1:6])]
        if extra:
            vs.insert(0, aux)
        return S.groebner(fs+list(extra), *vs, order="grevlex", domain=S.QQ)

    I = ideal({x[2]: 0}, select=True)
    tests = [x[4]*x[5], 4*x[1]**2-x[4]**2, 4*x[3]**2-x[5]**2]
    assert all(not I.reduce(f.expand())[1] for f in tests)
    fix = dict.fromkeys(x[1:6], 0) | {x[15]: 1}
    I = ideal(fix)
    Z = U.row_join(T).xreplace(fix)
    assert Z[:15, :] == S.zeros(15, 2)
    Z = Z[15:, :]
    assert Z == S.Matrix([
        [x[6], -x[12]-2*x[8]], [2*x[7], 2*x[11]], [2*x[10]+x[12], -x[13]],
    ])
    for i in (0, 2):
        minor = Z.extract([1, i], [0, 1]).det()
        assert not I.reduce((minor**2).expand())[1]
    det = Z.extract([0, 2], [0, 1]).det()
    aux = S.Symbol("aux")
    fix.update(dict.fromkeys([x[i] for i in (7, 11, 16, 18)], 0))
    I = ideal(fix, [aux*det-1])
    assert all(not I.reduce(x[i])[1] for i in (6, 9, 13, 14, 17))
    # x11 was set to zero. All remaining variables have H1 weight one.
    for sign in (-1, 1):
        sub = dict(zip(x[1:6], [S.Rational(sign, 2), 0, 0, 1, 0])) | {x[6]: 0, x[15]: 0}
        I = ideal(sub)
        tests = [x[i] for i in (7, 11, 12, 13, 14, 17, 18)]
        tests.extend([x[8]-x[10], x[16]+x[9]**2, x[10]*x[9]])
        if sign == -1:
            tests.append(x[9])
        assert all(not I.reduce(f.expand())[1] for f in tests)
    return M[:, 0]/2+M[:, 3]+M[:, 8]-M[:, 15]


def curve(Y):
    # The B1 field follows from [(-sp[9])^#, Psi_B0] by equivariance.
    assert (bracket(-sp[9], W[0]) == W[1]).all()
    psi = wedge(S.eye(5)[:, 3], S.Matrix([0, D/2, R, 0, 0]))
    psi -= wedge(S.eye(5)[:, 4], S.Matrix([D, R/2, 0, 0, 0]))
    q = field(-sp[9])
    jac = q.jacobian(chart)
    phi = sum((psi.diff(a)*v for a, v in zip(chart, q)), S.zeros(5))-jac*psi-psi*jac.T
    xi = -P*Y[:45, :]/6+S.Matrix(coord(2*c))
    fields = [field(T) for T in sp]
    e = S.Matrix([0, 0, 0, -D, -R])
    phi += wedge(e, S.Matrix.hstack(*fields)*xi)
    phi += sum((Y[a]*wedge(fields[i], fields[j]) for a, (i, j) in enumerate(pairs)), S.zeros(5))
    co = [
        {49: 1, 74: -1, 81: -1, 85: -1, 86: -1, 88: 1, 92: -1, 99: -1,
         104: -1, 112: 1, 116: -1, 119: 1, 124: -1},
        {92: 1, 49: 1, 44: 1, 38: 1, 12: 1, 13: 1, 37: 2, 23: 1, 74: 1,
         81: 2, 41: 1, 15: 1, 56: 1},
        {6: 1, 37: -2},
    ]
    terms = [V.combine({a: F(v) for a, v in row.items()}, E) for row in co]
    assert terms[0] == bivector([phi[i, j] for i, j in idx])
    for n in range(5):
        total = {}
        for i in range(3):
            if 0 <= n-i < 3:
                for key, val in schouten(terms[i], terms[n-i]).items():
                    total[key] = total.get(key, 0)+val
        assert not any(total.values())
    z = S.symbols("z")
    op = S.Matrix([[0, -z, 0, 0, 1], [0, 0, 0, 1, 0], [0, 0, 0, 0, 0],
                   [0, z, 0, 0, 0], [z, 0, 0, z, 0]])
    assert op**2 == S.diag(z, z, 0, z, z)
    vector = S.Matrix([sum(row.get(i, 0)*z**a for a, row in enumerate(co)) for i in range(126)])
    L = lie_action(5, op.subs(z, 0))+z*lie_action(5, op.diff(z))
    assert not any((L*vector).expand())
    assert not any((lie_action(5, S.diag(1, 1, -4, 1, 1))*vector).expand())


if __name__ == "__main__":
    curve(check_ideal(*kernel()))
    print("verified")
