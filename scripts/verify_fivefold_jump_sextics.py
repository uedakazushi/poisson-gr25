#!/usr/bin/env python3
"""Two rational five-dimensional generic fibres above the Pfaffian sextic."""

from argparse import ArgumentParser
import json
import sympy as S

from verify_fivefold_mixed_smooth import FORMS, X as GENERATOR, specialize
from verify_fivefold_mixed_triple import A, DEST as BASE, P, Q, coefficients, symtensor, w
from verify_fivefold_brho_constants import pfaffians
from verify_fivefold_b_constants import chart

DEST = BASE.with_name("fivefold_jump_sextics.json")
a, b, c, d, e = chart
FRAME = w(0)*w(1)
ROWS = {
    2: specialize(FORMS[8, 0], S.Rational(-3, 7), 1) | {2: 1},
    4: specialize(FORMS[8, 0], S.Rational(3, 5), 1) | {78: 1},
}


def action(g, M):
    return (g*M*g.T).applyfunc(S.factor)


def slices():
    t = S.Symbol("t")
    N = FRAME.inv()*GENERATOR*FRAME
    assert N**4 == S.zeros(5)
    h = S.eye(5)+t*N+t**2*N**2/2+t**3*N**3/6
    B = h*S.Matrix([[a, b], [b, c], [d, e], [1, 0], [0, 1]])
    moved = B*B[3:, :].inv()
    assert S.expand(moved[1, 1]-c+2*t) == S.expand(moved[2, 0]-d+t*e) == 0
    assert moved[2, 1] == e


def diagonal():
    l, t, lam, u = S.symbols("l t lam u")
    A0, C0, D0, F0, H0 = S.symbols("A C D F H")
    form = Q.matrix([A0, 0, C0, D0, 0, F0, 0, H0, 0, 0])
    K = Q.linear(S.diag(l, l*t), lam)
    assert action(K, form) == Q.matrix([
        l**4*t*A0, 0, l**4*t**3*C0, lam*l**3*D0, 0,
        lam*l**3*t*F0, 0, lam*l**3*t**2*H0, 0, 0,
    ])
    # Covectors of the kernel in the two elementary steps.
    p1, p2, p3, p4 = S.symbols("p1 p2 p3 p4")
    B = Q.linear(S.Matrix([[1, 0], [p3/p4, 1]]), 1)
    assert (B.inv().T*S.Matrix([0, p1, p2, p3, p4]))[3] == 0
    T0 = Q.shear(p1/p4, p2/p4)
    assert T0.inv().T*S.Matrix([0, p1, p2, 0, p4]) == S.Matrix([0, 0, 0, 0, p4])
    L = Q.linear(S.Matrix([[1, u], [0, 1]]), 1)
    assert action(L, form)[0, 2] == 2*C0*u


def tensor_matrix(row):
    M = S.zeros(5)
    for (j, k), poly in zip(P.pairs, symtensor(row)):
        if k < 5:
            assert not any(m[5] for m in poly)
            M[j, k] = S.factor(sum(v*S.prod(x**n for x, n in zip(chart, m)) for m, v in poly.items()))
            M[k, j] = -M[j, k]
    return M


def normal_form(i):
    row = A.pullback(5, FRAME, ROWS[i])
    z = S.SparseMatrix(126, 1, {(j, 0): v for j, v in row.items()})
    assert A.lie_action(5, FRAME.inv()*GENERATOR*FRAME)*z == S.zeros(126, 1)
    M = tensor_matrix(row)
    if i == 2:
        M = M.subs(c, 0)
    else:
        M = action(Q.linear(S.Matrix([[0, 1], [1, 0]]), 1), M.subs(d, 0))
    p0, p1, p2, p3, p4 = map(S.factor, pfaffians(M))
    assert p0 == p3 == 0 and p4 != 0
    R = action(Q.shear(p1/p4, p2/p4), M)
    L = Q.linear(S.Matrix([[1, -M[0, 2]/(2*M[1, 2])], [0, 1]]), 1)
    T = action(L, R)
    f, _, g, h, _, j, _, k, _, _ = coefficients(T)
    assert T == Q.matrix([f, 0, g, h, 0, j, 0, k, 0, 0])
    assert all(v != 0 for v in [f, g, h, j, k])
    U = S.factor(j**2*g/(k**2*f))
    V = S.factor(h*g/(k*f))
    values = dict(p4=p4, A=f, C=g, D=h, F=j, H=k, U=U, V=V)
    # Under a stabilizing diagonal element, the horizontal part
    # of the normalizing matrix changes by the indicated left factor.
    swap = S.eye(2) if i == 2 else S.Matrix([[0, 1], [1, 0]])
    shift = S.Matrix([[1, -M[0, 2]/(2*M[1, 2])], [0, 1]])*swap
    tau = S.symbols("tau")
    diag = S.diag(tau**3, tau)
    sub = {a: tau**6*a, b: tau**4*b, c: tau**2*c}
    assert all(S.cancel(v) == 0 for v in shift.subs(sub)*diag-swap*diag*swap*shift)
    return U, V, {name: str(v) for name, v in values.items()}


def second():
    U, V, data = normal_form(2)
    h = 2*a*e-b*d
    r = a/b
    s = (9*a*h+20*b**3*e)/(3*b*h)
    delta = 9*a**2+16*b**3
    assert S.cancel(V+1+28*b**3/(3*delta*h)) == 0
    assert S.cancel(s**2+U*(9*r**2+16*b)) == 0
    return data


def fourth():
    U, V, data = normal_form(4)
    R = 3*a*c-4*b**2
    P0 = 18*a**2-9*a*b*c+4*b**3
    delta = 9*a**2-18*a*b*c+3*a*c**3+16*b**3-3*b**2*c**2
    assert S.cancel(V+1+5*R**3*e**2/(4*P0*delta)) == 0
    x, t, X, m, u = S.symbols("x t X m u")
    L = 36*x**2*t-54*x*t+3+40*x*t**2+6*t-8*t**2
    P1 = 18*x-9+4*t
    D1 = 9*x**2*t-18*x*t+3+16*x*t**2-3*t
    assert S.cancel(U.subs({a: c**3*x**2*t, b: c**2*x*t})+9*L**2/(4*t*P1**2*D1)) == 0
    pencil = 9*L**2+4*u*t*P1**2*D1
    poly = S.Poly(S.cancel(pencil.subs({x: X+S.Rational(1, 3), t: m*X+S.Rational(3, 4)})/X**4), X)
    assert poly.degree() == 2
    alpha, beta, gamma = poly.all_coeffs()
    scale = 128*m**3*(2*m+9)/3
    conic = 16*u*m**2+(144*u+216)*m+324*u+243
    assert S.expand(beta**2-4*alpha*gamma-scale**2*u*conic) == 0
    assert S.expand(S.discriminant(conic, m)-46656*(u+1)) == 0
    data["quadratic"] = list(map(lambda f: str(S.factor(f)), poly.all_coeffs()))
    data["discriminant"] = str(S.factor(scale**2*u*conic))
    return data, poly.all_coeffs()


def witness_point(i, v, quadratic):
    """At (A,C,D,F,H)=(1,1,2,1,1), use r=1 or c=1 and absorb e in the frame."""
    if i == 2:
        b0 = -(v**2+9)/16
        a0 = b0
        h2 = -28*b0**3/(9*(9*a0**2+16*b0**3))
        e0 = (3*b0*h2*v-9*a0*h2)/(20*b0**3)
        d0 = (2*a0*e0-h2)/b0
        return (a0, b0, 0, d0, e0), None
    m = (567-v**2)/(8*v-360)
    w0 = v+4*m
    alpha, beta = [f.subs({S.Symbol("m"): m, S.Symbol("u"): 1}) for f in quadratic[:2]]
    X = (w0*128*m**3*(2*m+9)/3-beta)/(2*alpha)
    x, t = X+S.Rational(1, 3), m*X+S.Rational(3, 4)
    a0, b0 = x**2*t, x*t
    R = 3*a0-4*b0**2
    P0 = 18*a0**2-9*a0*b0+4*b0**3
    delta = 9*a0**2-18*a0*b0+3*a0+16*b0**3-3*b0**2
    return (a0, b0, 1, 0, 1), -12*P0*delta/(5*R**3)


PAIRS = [(i, j) for i in range(5) for j in range(i+1, 5)]
WITNESS = Q.matrix([1, 0, 1, 2, 0, 1, 0, 1, 0, 0])


def jet(i, v, quadratic, W, scale):
    point, e2 = witness_point(i, S.Integer(v), quadratic)
    if i == 4:
        assert e2 != 0
        W = W.subs(scale, e2)
    sub = dict(zip(chart, point))
    value = W.subs(sub)
    N = S.eye(5) if i == 2 else Q.linear(S.Matrix([[0, 1], [1, 0]]), 1)
    R = N*value*N.T
    p = pfaffians(R)
    assert p[0] == p[3] == 0
    g = S.Matrix([[1, -R[0, 2]/(2*R[1, 2])], [0, 1]])
    N = Q.linear(g, 1)*Q.shear(p[1]/p[4], p[2]/p[4])*N
    R = N*value*N.T
    t = R[2, 3]/R[1, 3]
    mu = R[0, 1]/t
    lam = R[2, 3]/(mu*t*t)
    M = N.inv()*Q.linear(S.diag(1, t), lam)
    inv = M.inv()
    assert inv*value*inv.T/mu == WITNESS
    J = S.Matrix([W[x, y] for x, y in PAIRS]).jacobian(chart).subs(sub)*M
    row = []
    for j in range(5):
        B = S.zeros(5)
        for k, (x, y) in enumerate(PAIRS):
            B[x, y] = J[k, j]
        T = inv*(B-B.T)*inv.T/mu
        row.extend(T[x, y] for x, y in PAIRS)
    return row


def symmetric_jets():
    rows = []
    for B in [S.diag(1, 0), S.Matrix([[0, 1], [1, 0]]), S.diag(0, 1)]:
        T = S.Matrix([[a, b], [b, c]])
        h = T*B*T
        r = S.Matrix([[d, e]])*B*T
        J = S.Matrix([h[0, 0], h[0, 1], h[1, 1], *r]).jacobian(chart)
        L = J*WITNESS+WITNESS*J.T
        rows.append([L[x, y].diff(z) for z in chart for x, y in PAIRS])
    return rows


def branch_bound(i, quadratic):
    row = A.pullback(5, FRAME, ROWS[i])
    scale = S.Symbol("scale")
    if i == 4:
        assert row[78] == 1
        row[78] = scale
    W = tensor_matrix(row)
    jets = [jet(i, v, quadratic, W, scale) for v in range(1, 4+i//2)]
    cols = [0, 1, 2, 4, 5, 10, 11]+([24] if i == 4 else [])
    det = S.Matrix(jets+symmetric_jets())[:, cols].det()
    residue = int(det.p)*pow(int(det.q), -1, 101) % 101
    assert residue == (5 if i == 2 else 69)
    return dict(columns=cols, determinant=str(det), mod_101=residue)


def compute():
    slices()
    diagonal()
    j4, quadratic = fourth()
    return {"J2": second(), "J4": j4, "jets": {str(i): branch_bound(i, quadratic) for i in [2, 4]}}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    report = compute()
    if args.write:
        DEST.write_text(json.dumps(report, indent=2)+"\n")
    else:
        assert json.loads(DEST.read_text()) == report
    print("PASS: J2, J4 normalization, invariant pencils and conic discriminant")
