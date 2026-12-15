#!/usr/bin/env python3
"""Sextic evaluation, birational type and projective strata of Q14."""

from argparse import ArgumentParser
import json
import sympy as S

from verify_fivefold_binary_quartic import quartic
from verify_fivefold_b_geometry import chart, check, base, a, b, c, d, e
from verify_fivefold_brho_constants import T, pfaffians, cubic
from verify_fivefold_jump_sextics import A as action, FRAME, DEST, diagonal

CERTIFICATE = DEST.with_name("fivefold_binary_evaluation.json")
t = S.Symbol("t")
sigma, k = 4*t-3, 4*t-5
Z = k*(2*d+e)/(2*e)
matrix = T.CAP.matrix


def linear():
    p = quartic(t)
    moved = action.pullback(5, FRAME, p)
    M = chart(moved)
    check(M-matrix([(a+b)/2, 3*c/2, -3*c/2, k*d/4, sigma*e/4,
                    (-k*d+e)/4, -sigma*e/4, 0, 0, 0]))
    return M, dict(euler={str(i):str(v) for i, v in sorted(moved.items())},
                   matrix=str(M))


def evaluation(M):
    diagonal()
    ps = pfaffians(M)
    check(ps-S.Matrix([0, 0, sigma*e**2/16, 0, -3*c*e/8]))
    assert not cubic(ps)
    shear = T.CAP.shear(0, -sigma*e/(6*c))
    upper = S.Matrix([[1, S.Rational(1, 2)], [0, 1]])
    L = T.CAP.linear(upper, 1)*shear
    h = 4*a+4*b+3*c
    reduced = (L*M*L.T).applyfunc(S.factor)
    A, C, D, F, H = h/8, -3*c/2, -e*(sigma*h-12*c)/(48*c), -k*(2*d+e)/8, -sigma*e/4
    check(reduced-matrix([A, 0, C, D, 0, F, 0, H, 0, 0]))
    U, V = S.factor(F**2*C/(H**2*A)), S.factor(D*C/(H*A))
    check(S.Matrix([V+1-12*c/(sigma*h), U*sigma+Z**2*(V+1)]))
    u, v, z = S.symbols("U V z")
    sig = -z*z*(v+1)/u
    inverse = {t:(sig+3)/4, a:(12*c/(sig*(v+1))-4*b-3*c)/4,
               d:e*(z/(sig-2)-S.Rational(1, 2))}
    check(S.Matrix([U.xreplace(inverse)-u, V.xreplace(inverse)-v, Z.xreplace(inverse)-z]))
    check(S.Matrix([expr.xreplace({u:U, v:V, z:Z})-key for key, expr in inverse.items()]))
    branches = []
    for q in [chart({125:1, 103:-1}), T.CAP.normal(0, 1, 1, 0, 0)]:
        p = pfaffians(q)
        assert cubic(p) == 0
        branches.append(1+int(not any(p[3:]) and p[1]**2 != 4*p[0]*p[2]))
    assert branches == [2, 1]
    return dict(reduced=str(reduced), U=str(U), V=str(V), special_branches=branches,
                inverse={str(i):str(v) for i, v in inverse.items()})


def quotient(M):
    u, s, r = S.symbols("alpha s r")
    X = S.zeros(5)
    X[3, 1], X[4, 0], X[3, 0] = 1, 1, -1
    R = S.diag(S.Matrix([[1, 0], [1, -1]]), 1, S.Matrix([[-1, -1], [0, 1]]))
    g = FRAME.inv()*R*FRAME
    x = FRAME.inv()*X*FRAME
    diag = FRAME.inv()*S.diag(1/u, 1/u, r, u, u)*FRAME
    phi = S.Matrix([[a,b], [b,c], [d,e], [1,0], [0,1]])
    upper = S.Matrix([[1, S.Rational(1, 2)], [0, 1]])
    data = []
    for h, vals, sign, weight in [
        (S.eye(5)+s*x, [a+s,b-s,c,d,e], 1, 1),
        (diag, [a*u**2,b*u**2,c*u**2,d*r*u,e*r*u], 1, u),
        (S.I*g, [-a-2*b-c,b+c,-c,d+e,-e], -1, -S.I),
    ]:
        moved = h*phi
        moved = moved*moved[3:, :].inv()
        a1, b1, c1, d1, e1 = vals
        check(moved-S.Matrix([[a1,b1],[b1,c1],[d1,e1],[1,0],[0,1]]))
        sub = dict(zip(base, vals))
        check(S.Matrix([Z.xreplace(sub)-sign*Z, weight**2/c1-1/c]))
        N = upper*h[:2,:2]*upper.inv()
        assert N.is_diagonal() and N[0, 0] == weight
        j = S.Matrix(vals).jacobian(base)
        check(j*M*j.T - (u**2 if h == diag else 1)*M.xreplace(sub))
        data.append(dict(action=list(map(str, vals)), multiplier=str(weight), sign=sign))
    return data


def geometry(M):
    P = 4*(a+b)/e
    Y = a-k*P*d/4
    coords = [P, d, Y, c, e]
    j = S.Matrix(coords).jacobian(base)
    target = matrix([1, 0, 0, 0, 0, 0, 0, 3*c/2, sigma*e/4, 0])
    check(j*M*j.T-target)
    assert S.factor(j.det()) != 0
    at_zero = [a, a+b, c, d, e]
    j = S.Matrix(at_zero).jacobian(base)
    check(j*M.subs(e, 0)*j.T-matrix([(a+b)/2, 3*c/2, 0, k*d/4, 0, 0, 0, 0, 0, 0]))
    return dict(coords=list(map(str, coords)), tensor=str(target))


def boundary(m):
    A, B, C, D, E, s = S.symbols("A B C D E s")

    def restrict(new, path):
        sub = dict(zip(base, path))
        jac = S.Matrix(new).jacobian(base).subs(sub)
        W = jac*m.subs(sub)*jac.T
        return W.applyfunc(lambda v: S.factor(S.cancel(v).subs(s, 0)))

    q0 = restrict([-1/a, b/a, c-b*b/a, d/a, e-b*d/a],
                  [1/s, B/s, C+B*B/s, D/s, E+B*D/s])
    q1 = restrict([a-b*b/c, b/c, -1/c, d-b*e/c, e/c],
                  [A+B*B/s, B/s, 1/s, D+B*E/s, E/s])
    rad = restrict([a/d, 1/d, b-a*e/d, c-b*e/d, -e/d],
                   [0, B, C-B*D, 1/s, -D/s])
    r1=restrict([c/e,1/e,a-b*d/e,b-c*d/e,-d/e],[A-B*C,B,0,-C/s,1/s])
    assert q0.row(0).is_zero_matrix and q1.row(2).is_zero_matrix
    check(q0.subs(B, 0)-matrix([0]*8+[-3*C*D/2, -(k-2)*D**2/4]))
    g, h = 2*B+1, B*(B+1)
    check(pfaffians(q1)-S.Matrix([0, 0, E**2*(4*t-9)/16, 0, 0]))
    check(q1.subs(E, 0)-matrix([-h, 0, 0, g*k*D/4, 0, 0, 0, 0, 0, 0]))
    special = q1.subs(t, S.Rational(9, 4))
    f = E*g*A/4-h*D
    assert special.row(4).is_zero_matrix
    assert special[0, 1] == -h or S.expand(special[0, 1]+h) == 0
    assert S.expand(special[1, 3]-E*g/4) == 0
    check(special*S.Matrix([f.diff(v) for v in [A, B, C, D, E]]))
    vertex = chart(quartic(t)).subs({a:0,b:0,c:0})
    assert vertex.is_zero_matrix

    check(rad.subs(D, 0)-matrix([0]*7+[-3*C/2, 0, 0]))
    m1 = matrix([0]*7+[(2*A-(4*C-3)*B)/4, C*(2*C-3)/4, (2*C-1)/4])
    check(r1-m1)
    poly = (2*C-1)*A-C*(2*C-3)*B
    check(m1*S.Matrix([0, 0, poly.diff(A), poly.diff(B), poly.diff(C)]))
    # Last line at infinity in the radical locus.
    j = S.Matrix([B/A, 1/A, C/A]).jacobian([A, B, C])
    last = (j*m1[2:,2:]*j.T).subs({A:1/b, B:a/b, C:c/b}).applyfunc(S.cancel)
    assert last.subs({b:0,c:0}).is_zero_matrix
    return dict(first=str(q0), second=str(q1), special=str(f),
                radical=str(r1), radical_integral=str(poly), other=str(rad))


def compute():
    m, data = linear()
    return dict(linear=data, evaluation=evaluation(m), quotient=quotient(m),
                geometry=geometry(m), boundary=boundary(m))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: sextic evaluation, rational coordinates and leaves for the quartic component")
