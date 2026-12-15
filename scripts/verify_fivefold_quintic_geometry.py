#!/usr/bin/env python3
"""First quintic component: two diagonal fields and projective boundary.

Reconstruct Q(t) from the Euler curve. Work over Q(t), and specialize the
rational shifts at t=0 separately. Verify the two boundary restrictions
using regularity of the original global bivector on the indicated charts.
"""

from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

from verify_fivefold_quintic import E, F, P, T, V as basis, curve, source

CERTIFICATE = Path(__file__).resolve().parents[1] / "certificates" / "fivefold_quintic_geometry.json"
a, b, c, d, e, t, z, h = S.symbols("a b c d e t z h")
chart = a, b, c, d, e
U, V = 1 - 9*a, 1 + 9*a
Z = d - U*c + (1-3*a)/(8*(t-1)) + 8*t*b/3 - 9*b**2
H = e + 9*b*c
X = S.Matrix([U*V, 3*b*(1-27*a), -3*z*(1+27*a)])
Y = S.Matrix([0, -8*t*b, 8*(t-1)*z])
K = 1 + 9*b*(27*a-1)/(8*(t-1)) + 81*b*z - 216*t*b**2 + 1458*b**3
pairs = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (1, 3),
         (1, 4), (2, 3), (2, 4), (3, 4)]


def original():
    point, _ = source()
    _, q = curve(point)

    def entry(i, j):
        value = 0
        for m, p in P.entry(q, i, j).items():
            assert not m[5]
            cp = sum(S.Rational(str(r))*(t/(t-1))**n
                     for (n,), r in p.to_dict().items())
            value += S.cancel((t-1)**2*cp)*S.prod(v**r for v, r in zip(chart, m[:5]))
        return value

    M = T.CAP.matrix([entry(i, j) for i, j in pairs])
    jac = S.Matrix([a, b, Z, c, H]).jacobian(chart)
    W = S.zeros(5)
    W[:3, 3], W[:3, 4], W[3, 4] = X, Y, K
    assert (jac*M*jac.T - (W-W.T).subs(z, Z)).applyfunc(S.cancel) == S.zeros(5)
    return M


def deriv(f, v):
    return sum(f.diff(w)*p for w, p in zip([a, b, z], v))


def shifts():
    f = 81*b*z/8 - 27*b**2/2 + 243*b**3/(4*t)
    g = -3*b/(8*(t-1))
    assert S.cancel(K - deriv(g, X) + deriv(f, Y) - 1) == 0
    f0, g0 = 81*b*z/8, 3*b/8 + 81*b**3/U
    alt = 3*b/8 - 81*b**3*(V+2)/V**2
    for G in (g0, alt):
        assert S.cancel((K - deriv(G, X) + deriv(f0, Y)).subs(t, 0)-1) == 0
    return list(map(str, (f, g, f0, g0, alt)))


def weight_checks():
    weights = S.Matrix([[1, 1, 1, 1], [-9, 9, 3, -3], [0, 0, -8*t, 8*(t-1)]])
    for j, f in enumerate((U, V, b, z)):
        assert S.expand(deriv(f, X) - (weights[1, j]-81*a)*f) == 0
        assert S.expand(deriv(f, Y) - weights[2, j]*f) == 0
    m, n = S.symbols("m n")
    sol = S.Matrix([-(m+2*n)/3, -(2*m+n)/3, m, n])
    assert (weights*sol).applyfunc(S.expand) == S.Matrix([0, 0, -8*m*t+8*(t-1)*n]).applyfunc(S.expand)
    triples = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    determinants = [weights[:, list(I)].det() for I in triples]
    assert [S.solve(d, t) for d in determinants] == [[u] for u in [0, 1, S.Rational(2,3), S.Rational(1,3)]]
    return dict(matrix=str(weights), minors=list(map(str, determinants)))


def transition():
    A, B, C, D, E1 = S.symbols("A B C D E")
    old = {a:1/A, b:B/A, c:C+B**2/A, d:D/A, e:E1+B*D/A}
    z1 = D - B**2 + (9-A)*C + (A-3)/(8*(t-1)) + 8*t*B/3
    assert S.cancel(A*Z.subs(old)-z1) == 0
    shifted = H + 3*b/8 + 81*b**3/U
    assert S.cancel(shifted.subs(old).subs(t, 0) - E1 - B*C
                    - B/8 - B**3/(A-9) - B*z1.subs(t, 0)/A) == 0
    return dict(zeta=str(z1), shifted_at_zero="E+B*C+B/8+B^3/(A-9)")


def boundary(M):
    A, B, C, D, L, s = S.symbols("A B C D L s")

    def restrict(new, path, tensor=M):
        # Evaluate all ten coefficients along a transverse rational arc.
        # The original section is regular on this chart, so its limit
        # is the restriction, including the normal coefficients.
        sub = dict(zip(chart, path))
        J = S.Matrix(new).jacobian(chart).subs(sub)
        W = J*tensor.subs(sub)*J.T
        return W.applyfunc(lambda v: S.factor(S.cancel(v).subs(s, 0)))

    q1 = restrict([a/d, 1/d, b-a*e/d, c-b*e/d, -e/d],
                  [0, B, C-B*D, 1/s, -D/s])
    q2 = restrict([a-b**2/c, d-b*e/c, e/c, b/c, 1/c],
                  [A, 0, 1/s, D, L/s])
    m1, m2 = S.zeros(5), S.zeros(5)
    m1[2, 3] = 3*B+D
    m1[3, 4] = -3*(27*B+D)
    m2[0, 1] = (9*A-1)**2*(9*A+1)
    m2[1, 2] = 2*(9*A-1)*(-3*L+4*t-4)
    assert (q1-m1+m1.T).applyfunc(S.expand) == S.zeros(5)
    assert (q2-m2+m2.T).applyfunc(S.expand) == S.zeros(5)
    assert S.Matrix([[3, 1], [81, 3]]).eigenvals() == {12: 1, -6: 1}
    u = (9*A+1)/(9*A-1)
    assert S.cancel((81*A**2-1)*u.diff(A) + 18*u) == 0
    return dict(radical=str(q1), hyperplane=str(q2))


def endpoints():
    # Representatives up to nonzero scalar.
    u = basis.combine({29: F(1,2)}, E)
    v = basis.combine({67: F(-1), 29: F(1,2)}, E)
    def chart_matrix(q):
        def item(i, j):
            return sum(S.Rational(str(r))*S.prod(x**n for x, n in zip(chart, m[:5]))
                       for m, r in P.entry(q, i, j).items())
        return T.CAP.matrix([item(i, j) for i, j in pairs])

    x, y = S.Matrix([0, 0, 1, 1, 0]), S.Matrix([0, 0, 0, a, b])
    M = chart_matrix(u)
    assert M[3, 4] == b and sum(bool(r) for r in M) == 2
    assert chart_matrix(v) == x*y.T-y*x.T
    return dict(pure=str(M), mixed=str(chart_matrix(v)))


def compute():
    M = original()
    return dict(X=str(X), Y=str(Y), K=str(K), shifts=shifts(),
                weights=weight_checks(), coordinates=transition(),
                boundary=boundary(M), endpoints=endpoints())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: projective geometry of the first quintic family")
