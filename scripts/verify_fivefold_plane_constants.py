#!/usr/bin/env python3
"""Seven orbit closures: constant intersections and generic evaluation fields."""

from argparse import ArgumentParser
import json
import sympy as S

from verify_fivefold_jump_sextics import DEST as BASE, tensor_matrix, chart, Q, coefficients
from verify_fivefold_mixed_triple import A, w
from verify_fivefold_nonvertical_e5 import at, bracket, evaluate, orbit, rank
from verify_fivefold_brho_constants import pfaffians, cubic
from verify_fivefold_plane_regular import graphs, section

DEST = BASE.with_name("fivefold_plane_constants.json")
a, b, c, d, e = chart
FRAME = w(0)*w(1)
# The representatives in the plane chart after three torus normalizations.
RAW = {
    (32, 1): "3:-6/7 14:-1 16:3/7 24:5/7 27:1/7 42:-5/7 47:-2/7 57:1 67:1 91:1 103:-1",
    (33, 10): "2:1 12:-5 20:3/7 33:1 40:-7 60:-3/7 63:-2/7 65:-3/7 71:1 96:1",
    (36, 9): "12:-1/9 34:1/7 40:5/9 48:1 54:1 64:1/7 71:1 97:-2/7 102:1",
    (38, 13): "14:-1/7 20:-1/5 27:1/7 32:1 33:1 42:-3/7 47:-2/7 60:3/5 63:-4/5 65:3/5 91:1 96:1",
    (39, 7): "20:-9 33:1 51:5/7 53:-1/7 60:11 63:-6 65:11 83:10/7 94:-5/7 96:1 101:1 109:1",
    (32, 19): "14:-1/4 27:-2 35:1/2 42:-1/2 47:-1/2 67:1 91:1 103:1",
    (32, 20): "14:-10/7 27:-1/2 35:7/2 42:-2 47:1 67:1 91:1 103:1",
}
ROWS = {key: {int(i): S.Rational(v) for i, v in
              (item.split(":") for item in data.split())} for key, data in RAW.items()}


def profile(key, row):
    point = at(row)
    assert not bracket(point, point)
    M = tensor_matrix(row)
    pf = pfaffians(M)
    assert any(pf)
    if key == (32, 1):
        equation, size = "Theta", 9
        assert S.expand(M[0, 1]*pf[3]**2+M[0, 2]*pf[3]*pf[4]+M[1, 2]*pf[4]**2) == 0
    elif key in [(33, 10), (39, 7)]:
        equation, size = "Psi", 9
        assert S.expand(cubic(pf)) == 0
    elif key in [(36, 9), (38, 13)]:
        equation, size = "Omega8", 8
        assert pf[3] == pf[4] == 0
    else:
        equation, size = "A=B=C=0", 7
        assert M[:3, :3] == S.zeros(3)

    def contains(N):
        p = pfaffians(N)
        if size == 7:
            return N[:3, :3] == S.zeros(3)
        if size == 8:
            return p[3] == p[4] == 0
        if equation == "Psi":
            return cubic(p) == 0
        return N[0, 1]*p[3]**2+N[0, 2]*p[3]*p[4]+N[1, 2]*p[4]**2 == 0

    assert contains(Q.matrix([0, 1, 0, 0, 0, 0, 0, 0, 0, 1])) == (size != 7)
    assert contains(Q.normal(0, 1, 1, 0, 0)) == (equation == "Psi")
    test = rank(evaluate(orbit(point)), size)
    return dict(euler=RAW[key], equation=equation, evaluation=test,
                vertical=list(map(str, [S.factor(pf[i]) for i in [3, 4]])))


def transformed(k):
    point = A.pullback(5, FRAME, ROWS[32, k])
    vec = S.SparseMatrix(126, 1, {(i, 0): x for i, x in point.items()})
    H = S.diag(3, 1, 5, -3, -1)
    assert A.lie_action(5, H)*vec == -6*vec
    N = S.zeros(5)
    N[2, 4] = 1
    N[0, 3] = -1
    assert (A.lie_action(5, N)*vec == S.zeros(126, 1)) == (k == 1)
    assert S.Matrix.hstack(*(B*vec for B in A.lie_actions(5))).rank() == (14 if k == 1 else 15)
    p, q, r = S.symbols("p q r")
    diag = S.diag(p, q, r, 1/p, 1/q)
    image = A.pullback(5, diag, point)
    weights = {S.cancel(image[i]/v) for i, v in point.items()}
    assert weights == {p*q/r**2, 1/(q*r), q**2/(p*r)} | ({1/p**2} if k == 1 else set())
    return tensor_matrix(point)


def action(M, g):
    return (g*M*g.T).applyfunc(S.factor)


def elliptic():
    M = transformed(1)
    K = action(M, Q.linear(S.Matrix([[0, 1], [1, 0]]), 1))
    assert K[0, 1] == pfaffians(K)[4] == 0
    B = K[0, 2]
    L = action(K, Q.linear(S.Matrix([[1, 0], [-K[1, 2]/B, 1]]), 1))
    R = action(L, Q.shear(L[2, 3]/B, -L[0, 4]/B))
    u = 6*c*(a+e)-24*b**2+7*b*c**2
    v = 16*b**3-7*b**2*c**2-4*c**2*d
    j = -(1728*b**3-1176*b**2*c**2+196*b*c**4+180*b*u-49*c**2*u+12*v)/(84*c**2)
    assert B == 4*c/7
    target = Q.matrix([0, B, 0, -B, 0, 0, u/(7*c), 0, v/(7*c**2), j])
    assert all(S.cancel(x) == 0 for x in R-target)
    X, h, r, V = S.symbols("X h r V")
    relation = 196*h*r**2-(1176*h**2+49*X)*r+1728*h**3+180*X*h+12*X*(1-V)
    G, I, J = R[1, 4], R[2, 4], R[3, 4]
    t = v/u
    assert S.cancel(relation.xreplace({X: u/t**2, h: b/t, r: c**2/t, V: -J/I})) == 0
    assert S.cancel(-4/(-B*I**2/G**3)-u/t**2) == 0
    disc = S.discriminant(relation, r)
    assert S.degree(disc, h) == 4
    test = S.discriminant(disc.subs({X: 1, V: 2}), h)
    assert test
    return dict(chart=list(map(str, coefficients(M))), quintic_normal=list(map(str, coefficients(R))),
                quartic=str(disc), discriminant_at_1_2=str(test))


def mixed_data(M):
    _, _, _, D, E, F, G, H, I, _ = coefficients(M)
    return tuple(map(S.factor, (E-F, G-H, D, E+2*F, H+2*G, I)))


def invariants(mixed):
    l, m, U, V, R, T = mixed
    N = U*m**3-V*m**2*l+R*m*l**2-T*l**3
    Hess = (V**2-3*U*R)*m**2-(V*R-9*U*T)*m*l+(R**2-3*V*T)*l**2
    disc = V**2*R**2-4*U*R**3-4*V**3*T-27*U**2*T**2+18*U*V*R*T
    return list(map(S.factor, (N, Hess, disc)))


def covariance():
    p, q, r, s, D, E, F, G, H, I, J, x, y = S.symbols("p q r s D E F G H I J x y")
    g = S.Matrix([[p, q], [r, s]])
    M = Q.matrix([0, 0, 0, D, E, F, G, H, I, J])
    L = Q.linear(g, 1)
    l, m, U, V, R, T = mixed_data(L*M*L.T)
    assert all(S.expand(c) == 0 for c in S.Matrix([l, m])-g.det()*g*S.Matrix([E-F, G-H]))
    X, Y = p*x+r*y, q*x+s*y
    assert S.expand(U*x**3+V*x**2*y+R*x*y**2+T*y**3
                    -D*X**3-(E+2*F)*X**2*Y-(H+2*G)*X*Y**2-I*Y**3) == 0


def six(k):
    M = transformed(k)
    assert M[:3, :3] == S.zeros(3) and M[3, 4].diff(d) == -S.Rational(5, 2)
    values = mixed_data(M)
    assert not set().union(*(v.free_symbols for v in values)) & {d, e}
    expected = {
        19: (-3*(5*a-2*b)/4, (2*b+3)/2, 0, 3*a, 2*b, -1),
        20: (-3*(23*a-21*b)/14, -(61*b-63)/14, 6*b**2, 6*(a+14*b)/7, 2*(10*b+21)/7, 2)
    }[k]
    assert all(S.expand(z.subs(c, 1)-u) == 0 for z, u in zip(values, expected))
    N, H, D = invariants(expected)
    assert S.gcd(S.gcd(N, H), D) == 1
    j, z = S.symbols("j z")
    f, g = S.Poly(H-j*N, a), S.Poly(D-z*N, a)
    assert f.degree() == g.degree() == 3 and not (f.LC().has(b) or g.LC().has(b))
    result = S.resultant(f.as_expr(), g.as_expr(), a)
    poly = S.Poly(result, j, z)
    fixed = (3*b+4) if k == 19 else (9747*b**2-19698*b+9947)
    assert S.Poly(poly.content(), b).monic() == S.Poly(b**6*fixed**2, b, domain=S.QQ).monic()
    moving = S.Poly(poly.primitive()[1].as_expr(), b)
    test = S.discriminant(moving.as_expr().subs({j: 1, z: 2}), b)
    assert moving.degree() == 6 and test and moving.LC().subs({j: 1, z: 2})
    return dict(chart=list(map(str, coefficients(M))), mixed=list(map(str, values)),
                N=str(N), Hessian=str(H), discriminant=str(D),
                leading=[str(f.LC()), str(g.LC())], fixed=str(poly.content()),
                moving=list(map(str, moving.all_coeffs())), test=str(test))


def compute():
    assert {key: section(row) for key, row, _ in graphs() if key in ROWS} == ROWS
    covariance()
    return dict(intersections={f"{i},{k}": profile((i, k), row) for (i, k), row in ROWS.items()},
                elliptic=elliptic(), six={str(k): six(k) for k in [19, 20]})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        DEST.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert json.dumps(data, indent=2)+"\n" == DEST.read_text()
    print("PASS: seven plane intersections, genus one and two degree-six closures")
