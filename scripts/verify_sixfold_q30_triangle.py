#!/usr/bin/env python3
"""Moving flag chart of C_{26,triangle,2} and the three tangents along D.

The change of variables, the removal of its poles, and the comparison with
the moving frame of C are identities over rational function fields.
"""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json

import sympy as S
import polyvectors as P
import verify_sixfold_ga3_three_points as G
import verify_sixfold_q30_candidates as C
import verify_sixfold_q30_new_component as U

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / "certificates/sixfold_q30_triangle.json"
X, Y, Z = U.X, U.Y, U.Z
xx = list(G.X)
z = S.Matrix(G.z)
R = S.Rational


def zero(M):
    assert all(S.cancel(c) == 0 for c in M)


def mixed(u, m, a1, h, s, w, c, d, k, a, b, l):
    """The reconstructed {z_i,y_j} block, after removing the last row shear."""
    p = s*z[0] + (w-u*s)*z[1] - s*c*z[2]
    b00 = (-w*a+m*b)/s + c*d*l + u*(k+1)*a + u**2*b
    return S.Matrix([
        [b00+m*z[0]+u*a1*z[1]+c*(h*d-m)*z[2]+u**2*p,
         k*a+u*b+a1*z[1]+u*p, c*(l+h*z[2])],
        [a+u*b+m*z[1]+u*p, b+p, 0],
        [d*(l+h*z[2]), 0, l+h*z[2]],
    ])


def chart_identities():
    # The column change (x,y) -> (Delta*x, c*x+y). Adding lambda_0 y'
    # to x' only changes the scalar part of the graph matrix.
    det, c = S.symbols('Delta c')
    d1, d2 = 1+c, 1-c
    t, r = det/d1, -det/d2
    order = [0, 2, 4, 1, 3, 5]
    model = G.F.inv()*G.model(True)*G.F.inv().T
    model = model[order, order].xreplace(dict(zip(xx, G.F*S.Matrix(G.coords))))
    D = S.diag(1, d1, d2)
    M = (det*D.inv()).row_join(S.zeros(3)).col_join((c*S.eye(3)).row_join(D))
    actual = M*model.xreplace(dict(zip(z, D*z/det)))*M.T
    m = 2*G.a-G.h*G.r/(2*G.a)
    q = 4*G.a-m
    a1, a2 = G.a*d1**2, G.a*d2**2
    h = d2*G.h
    omega = (2*d1*G.a-m)/(r-t)
    v = det*G.A/d1
    expected = mixed(0, m, a1, h, -G.h*G.k/G.a, G.w*d1,
                     a2/h, q/h, a1/m, v, det*G.B, det*G.D)
    zero(actual[:3, :3])
    zero(actual[:3, 3:]-expected)
    yy = actual[3:, 3:]
    linear = yy-yy.subs(dict.fromkeys(z, 0))
    zero([linear[0, 1]-omega*z[1], linear[0, 2]-omega*z[2], linear[1, 2]])

    # Arbitrary shears in row zero, leaving the flag fixed.
    u, v, m, a1, h, s, w, c, d, k, a, b, l = S.symbols("u v m a1 h s w c d k a b l")
    P0 = S.Matrix([[1, u, v], [0, 1, 0], [0, 0, 1]])
    initial = mixed(0, m, a1, h, s, w, c-v, d-v, k, a, b, l)
    final = mixed(u, m, a1, h, s, w, c, d, k, a, b, l)
    zero(P0*initial.xreplace(dict(zip(z, P0.inv()*z)))*P0.T-final)

    # Reconstruct all coefficients without dividing by the eigenvalue gap t.
    t, j, k, delta, omega = S.symbols("t J K delta omega")
    x = k*(2-delta*t/j)/(k-1)
    r = t*x
    f = 1-delta*t/j
    a1 = t*(x-1)*omega*x/f
    m = a1/k
    h = -t**2*(x-1)*omega/(f*j)
    d1, d2 = 2*x/(x-1), -2/(x-1)
    scale = a1/d1**2
    a2 = scale*d2**2
    q = 4*scale-m
    zero([m-2*d1*scale+(r-t)*omega, q-a2-delta*h, j*h+r*a2])


def frame():
    """L_0 and L'_0, with the ordering of verify_sixfold_q30_candidates."""
    coords = C.C.L.Span()
    for i, v in enumerate(P.B):
        coords.add(P.sparse_column(v), i)
    n = [[Fraction(i == j) for j in range(5)] for i in range(5)]
    ni = [row[:] for row in n]
    n[0][2], n[3][4] = Fraction(14), Fraction(-25)
    ni[0][2], ni[3][4] = Fraction(-14), Fraction(25)
    columns = []
    for row in C.ROWS:
        v = C.conjugate_B(row, n, ni)
        residual, col = coords.solve(P.sparse_column(v))
        assert not residual
        columns.append(col)
    weights = [w[2]-w[3] for w in C.BWEIGHTS]
    keys = sorted(set().union(*columns), key=lambda k: (weights[k], k))
    mat = S.Matrix([[R(str(col.get(i, 0))) for i in keys] for col in columns])
    reduced, pivots = mat.rref()
    assert len(pivots) == 24
    return [[{i: c for i, c in zip(keys, reduced.row(j))
              if c and weights[i]-weights[keys[pivot]] == d}
             for j, pivot in enumerate(pivots)] for d in (0, 1)]


def fields_on_graph():
    graph = S.Matrix(3, 2, xx).col_join(S.eye(2))
    vectors = []
    for i, j in P.labels:
        a = S.zeros(5)
        a[i, j] = 1
        if i == j:
            a[4, 4] = -1
        y = a*graph
        vectors.append((y[:3, :]-graph[:3, :]*y[3:, :]).reshape(6, 1))
    return [vectors[i]*vectors[j].T-vectors[j]*vectors[i].T for i, j in P.gpairs]


def column(M):
    """All 15 entries, each ordered by x0,y0,x1,y1,x2,y2,1."""
    out = []
    for i, j in P.pairs:
        poly = S.Poly(M[i, j], *xx)
        assert poly.total_degree() <= 1
        out.extend(poly.coeff_monomial(m) for m in xx+[1])
    return S.Matrix(out)


def normalized_jet(diamond=False):
    # Evaluate the first-order part of the reconstructed chart along D.
    u, f, s, omega = R(7, 5), R(14, 25), -625, -25*Z
    k = -u*Y/(X-u*Y)
    g = S.Integer(1) if diamond else S.factor(2*k/(k-1))
    a1 = omega*(g-1)*g
    m = S.factor(a1/k)
    e = S.symbols('e')
    T = S.Matrix([[0, u*e, f], [0, e, 0], [0, 0, g*e]])
    r = mixed(u, e*m, e*a1, 0, s, u*s, 0, -R(2, 175), k, X-u*Y, Y, 175)
    b = S.Matrix([[0, 120050+omega*z[1], 75+omega*z[2]],
                  [-120050-omega*z[1], 0, -250], [-75-omega*z[2], 250, 0]])
    Q = S.zeros(3).row_join(r).col_join((-r.T).row_join(b))
    D = S.eye(3)+e*S.Matrix([[0, 0, 0], [0, 0, 0], [-1/f, u/f, 0]])
    T1 = D*(T-e*S.eye(3))*D.inv()
    zero(T1.diff(e).subs(e, 0)-S.diag(0, 0, g-2))
    H = D.row_join(D*(T-e*S.eye(3))).col_join(S.zeros(3).row_join(D))
    v = S.Matrix(xx)[[0, 2, 4, 1, 3, 5], :]
    order = [0, 3, 1, 4, 2, 5]
    A = (H*Q*H.T)[order, order].xreplace(dict(zip(z, H.inv()*v)))
    return column(A.subs(e, 0)), column(A.diff(e).subs(e, 0)), 25*(g-2)


def compare():
    fields = fields_on_graph()

    def tensor(row):
        return column(sum((c*fields[i] for i, c in row.items()), S.zeros(6)))

    W, V = [S.Matrix.hstack(*(tensor(r) for r in rows)) for rows in frame()]
    piv = list(W.T.rref()[1])
    assert len(piv) == 24
    pick = W[piv, :].inv()

    def coordinates(A):
        return pick*A[piv, :]

    def reduce_column(A):
        return (A-W*coordinates(A)).applyfunc(S.factor)

    q, tangent, speed = normalized_jet()
    zero(reduce_column(q))
    qrow = U.C.L.QROW.copy()
    U.add(qrow, U.C.Q.ADDITIONS, 1)
    base = {i: R(str(c)) for i, c in qrow.items()}
    for i, c in [(68, 279-X), (123, Y-140), (77, 25*(Z-5)), (24, 14*(Z-5))]:
        base[i] = base.get(i, 0)+c
    zero(q-tensor(base))
    N = tensor(U.extend(U.coordinates()[1], U.fixed_basis()))
    n = reduce_column(N)
    dr = V*coordinates(q)
    c = -5*Y*Z/(2*X)
    zero(reduce_column(tangent-speed*dr)-c*n)
    assert any(n)
    origin = {X: 279, Y: 140, Z: 5}
    zero(dr.subs(origin)-R(5, 28)*tensor({84: 56, 85: -28, 201: -75, 83: -14}))
    dp2 = (245000*R(5, 28)*speed-122500*c).subs(origin)
    assert dp2 == R(32812500, 279)
    return {
        "field": "Q(X,Y,Z)",
        "frame_pivots": piv,
        "N_nonzero_remainder": {str(i): str(v) for i, v in enumerate(n) if v},
        "moving_frame_speed": str(S.factor(speed)),
        "N_coefficient": str(c),
        "frame_derivative_multiplier_q30": "5/28",
        "commutator_p2_derivative_q30": str(dp2),
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    chart_identities()
    data = {"chart_identities": True, "comparison": compare()}
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+'\n')
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print('PASS: moving flag chart and the three normal lines along D')
