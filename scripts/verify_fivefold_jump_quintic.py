#!/usr/bin/env python3
"""The orbit J,10 over the quintic, its rational slice and projective leaves.

All computations are identities over Q. Boundary values are computed
from the globally regular tensor on rational arcs in chart coordinates.
"""

from argparse import ArgumentParser
import json
import sympy as S

from verify_fivefold_b_geometry import chart, check, base, a, b, c, d, e
from verify_fivefold_brho_constants import T, pfaffians
from verify_fivefold_mixed_double import DEST, M9
from verify_fivefold_quintic import normalized, check_normalization

CERTIFICATE = DEST.with_name("fivefold_jump_quintic.json")
row = M9(1, S.Rational(2, 5), S.Integer(1)) | {21: 1, 11: 1}
delta = a*c-b*b
matrix = T.CAP.matrix


def evaluation(q):
    check_normalization()
    p = pfaffians(q)
    assert S.factor(p[3]+2*c*c*delta**2) == 0
    assert S.factor(p[4]-2*b*c*delta**2) == 0
    assert S.expand(q[0, 1]*p[3]**2+q[0, 2]*p[3]*p[4]+q[1, 2]*p[4]**2) == 0
    upper = T.CAP.linear(S.Matrix([[1, -b/c], [0, 1]]), 1)
    m = (upper*q*upper.T).applyfunc(S.cancel)
    assert not m[0, 1] and not S.cancel(pfaffians(m)[4])
    slots = [(0, 2), (1, 2), (0, 3), (0, 4), (1, 4), (2, 3), (2, 4), (3, 4)]
    B, D, G, I, J = [S.factor(v) for v in normalized(*(m[i, j] for i, j in slots))]
    tests = [B, D, G, G/D, (D*I-B*J)/D**2, (I/D).diff(d)]
    assert all(S.cancel(x-y) == 0 for x, y in zip(tests, [
        -2*c*delta, 2*b*delta/c**2, c*delta, c**3/(2*b),
        3*c**4/(5*delta), -12*c**5/(25*delta**2)
    ], strict=True))
    assert S.cancel(I-I.subs(d, 0)-d*I.diff(d)) == 0
    point = {a:2, b:1, c:1, d:0, e:0}
    open_values = [v.subs(point) for v in [p[3], B, D, G, D*I-B*J]]
    assert all(open_values)
    r, mu, nu = S.symbols("rho mu nu")
    B0, D0, G0, I0, J0 = S.symbols("B0 D0 G0 I0 J0")
    b1 = c**3*D0/(2*r**2*G0)
    delta1 = 3*c**4*D0**2/(5*r**3*(D0*I0-B0*J0))
    assert S.cancel(c**3/(2*b1)-r**2*G0/D0) == 0
    assert S.cancel(3*c**4/(5*delta1)-r**3*(D0*I0-B0*J0)/D0**2) == 0
    substitution = {mu:B/(r**2*B0), nu:D*r**2*B0/(B*D0)}
    rhs = [mu*r**2*B0, mu*nu*D0, mu*nu*r**2*G0,
           mu*nu*r**3*I0, mu*nu**2*r*J0]
    target = [B, D, D*r**2*G0/D0, D*r**3*I0/D0, D**2*r**3*B0*J0/(B*D0**2)]
    assert all(S.cancel(x.xreplace(substitution)-y) == 0
               for x, y in zip(rhs, target, strict=True))
    assert S.cancel((D*target[3]-B*target[4])/D**2
                    - r**3*(D0*I0-B0*J0)/D0**2) == 0
    qstar = chart({125: 1, 103: -1})
    assert qstar == matrix([0, 1, 0, 0, 0, 0, 0, 0, 0, 1])
    assert list(pfaffians(qstar)[3:]) == [0, 0]
    # g = l*swap, lambda = l, l^4 = -1 acts as minus the swapped bivector.
    swap = T.CAP.linear(S.Matrix([[0, 1], [1, 0]]), 1)
    assert -swap*qstar*swap.T == qstar
    const = matrix(S.symbols("A B C D E F G H I J"))
    moved = -swap*const*swap.T
    assert (moved[0, 1], moved[0, 2], moved[1, 2]) == (const[1, 2], const[0, 2], const[0, 1])
    assert list(pfaffians(moved)[3:]) == list(pfaffians(const)[3:])[::-1]
    return dict(vertical_pfaffians=list(map(str, map(S.factor, p[3:]))),
                coefficients=list(map(str, [B, D, G, I, J])),
                inverse=[str(b1), str(delta1)], slope=str(S.factor(tests[-1])),
                nonzero_witness=list(map(str, open_values)), qstar_discriminant=1,
                exchange=str(swap))


def quotient():
    s, beta, rho = S.symbols("s beta rho")
    X = S.zeros(5)
    X[2, 4], X[4, 1] = 1, -1
    assert X**3 == S.zeros(5)
    diag = S.diag(beta**(-3), beta, beta**(-3), beta**3, 1/beta)
    z = S.Matrix([[a, b], [b, c], [d, e], [1, 0], [0, 1]])
    moved = diag*(S.eye(5)+s*X+s**2*X**2/2)*z
    horizontal = moved[:2, :]*moved[3:, :].inv()
    w, t = 1-s*c, beta**2
    u, v, h = horizontal[0, 1], horizontal[1, 1], horizontal.det()
    check(S.Matrix([u-b/(w*t), v-c*t/w, h-delta/(w*t*t)]))
    factor = t**2/w
    check(S.Matrix([v**3/u-factor**2*c**3/b, v**4/h-factor**3*c**4/delta]))
    T0, W0 = c/rho, c**2/rho
    assert S.cancel(T0*c/W0) == S.cancel(T0**2*rho/W0) == 1
    assert diag.subs(beta, -1) == -S.eye(5)
    return dict(c=str(S.factor(v)), rho=str(factor*rho), slice=[str(T0), str(W0)])


def geometry(q):
    transformed = (-c/delta, b/delta, -a/delta,
                   (c*d-b*e)/delta, (a*e-b*d)/delta)
    jac = S.Matrix(transformed).jacobian(base)
    m = matrix([0, 2*a, 4*b/5, -2*a*b, -2*a*c, -4*b*b/5, 1-4*b*c/5,
                (2*b*c-2*d+5)/5, 2*(c*c+2*e)/5, -2*(2*b*e+c*d)/5])
    check(jac*q*jac.T-m.subs(dict(zip(base, transformed)), simultaneous=True))
    Y, U = e+c*c/2, d+b*c-S.Rational(5, 2)
    V = c-4*b*Y/5
    p = S.Matrix([a, U, V, b, Y]).jacobian(base)
    assert abs(p.det()) == 1
    target = S.zeros(5)
    target[0, 2], target[1, 2], target[3, 4] = 2*a, 2*U/5, 1
    check(p*m*p.T-target+target.T)
    coords = [U, 5*V/(2*U), b, Y, U**5/a]
    jac = S.Matrix(coords).jacobian(base)
    target = S.zeros(5)
    target[0, 1] = target[2, 3] = 1
    check(jac*m*jac.T-target+target.T)
    return m, dict(matrix=str(m), coords=list(map(str, coords)))


def boundary(q, m):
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
    assert q0.row(0).is_zero_matrix and q1.row(2).is_zero_matrix
    assert pfaffians(q0) == S.Matrix([18*B**3/5, 0, 0, 0, 0])
    assert pfaffians(q1) == S.Matrix([0, 0, 18*B**3/5, 0, 0])
    jac = S.eye(5)
    jac[4, 2] = C
    t0 = matrix([0, 0, 0, 0, 0, 0, 0, 8*D/5, 4*(E+C*C/2)/5, 0])
    t1 = matrix([0, 0, 0, 0, -2*A, 0, 0, 0, 0, -2*D/5])
    check(jac*q0.subs(B, 0)*jac.T-t0)
    check(q1.subs(B, 0)-t1)
    # Applying both symplectic swaps twice reverses the radical row.
    R = S.diag(1, 1, 1, -1, -1)
    vertex = R*q.subs({a:0, b:0, c:0, d:-D, e:-E})*R.T
    check(vertex-matrix([0]*9+[8*D/5]))
    rad = restrict([a/d, 1/d, b-a*e/d, c-b*e/d, -e/d],
                   [0, B, C-B*D, 1/s, -D/s])
    check(rad-matrix([0]*7+[4*B/5, 0, 6*D/5]))
    return dict(first=str(q0), second=str(q1), vertex=str(vertex), radical=str(rad))


def compute():
    q = chart(row)
    m, data = geometry(q)
    return dict(row={str(i):str(x) for i, x in sorted(row.items())},
                evaluation=evaluation(q), quotient=quotient(),
                geometry=data, boundary=boundary(q, m))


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
    print("PASS: rational evaluation fiber, Darboux coordinates and projective strata of J,10")
