#!/usr/bin/env python3
"""A second quintic evaluation component from the vertical Z3 orbit.

All identities are checked over Q. Reconstruct the surface representative,
the transverse line, the quadratic Jacobi kernel and the full obstruction
ranks. Check the orbit and evaluation comparisons in the normalized chart.
"""

from argparse import ArgumentParser
import json
import sympy as S

from verify_fivefold_omega8_samples import E, F, L, P, Q, V, lie, sample
from verify_fivefold_omega8_open import ranks
from verify_fivefold_omega8_transverse import bracket, encode
from verify_fivefold_brho_constants import T, pfaffians

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_z3.json")
a, b, c, d, e, t = S.symbols("a b c d e t")
chart = (a, b, c, d, e)
pairs = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (1, 3), (1, 4),
         (2, 3), (2, 4), (3, 4)]
base = {14: -2, 27: 2, 29: 6, 42: 10, 47: -4, 91: 2,
        116: F(1, 2), 118: F(5, 2), 121: F(-3, 2)}
direction = {105: 1, 29: F(-1, 2)}
old_direction = {105: 1, 50: 6, 48: -3, 29: -2}
tensor = T.CAP.matrix([
    -b, -4*c, 0, -8*a*b + d, -8*a*c - 2*e, 4*b**2 + t, 4*b*c,
    16*b*c, 16*c**2, -8*b*e + (12-t)*b - 4*c*d,
])


def matrix(tensor):
    values = []
    for i, j in pairs:
        v = 0
        for m, k in P.entry(tensor, i, j).items():
            assert not m[5]
            v += S.Rational(str(k)) * S.prod(
                x**r for x, r in zip(chart, m[:5], strict=True)
            )
        values.append(v)
    return T.CAP.matrix(values)


def check_transform(q, moved, target):
    jac = S.Matrix(moved).jacobian(chart)
    rhs = target.subs(dict(zip(chart, moved)), simultaneous=True)
    assert all(S.cancel(v) == 0 for v in jac*q*jac.T - rhs)


def normalize(p, X):
    pi = sample("Z3")
    old_X = V.combine(old_direction, E)
    assert not bracket(pi, old_X) and not bracket(old_X, old_X)
    assert (matrix(p) + t*matrix(X) - tensor).applyfunc(S.expand) == S.zeros(5)
    q = matrix(pi) + t*matrix(old_X)
    h = 6*c + 1
    steps = [
        (a + b/12 + c/576 + S.Rational(1, 1152),
         b + c/24 + S.Rational(1, 48), c, d + e/24, e),
        (a - 6*b*b/h, 4*b/h, (10*c-1)/h, d - 6*b*e/h, 4*e/h),
        (a, b, c, d + a/4 - 41*b/384 + (205-32*t)/768,
         e + b/4 - 41*c/384 + S.Rational(33, 384)),
    ]
    values = chart
    for step in steps:
        values = tuple(S.cancel(S.sympify(v).subs(
            dict(zip(chart, values)), simultaneous=True)) for v in step)
    check_transform(q, values, 4*tensor)
    return dict(change=list(map(str, values)), normalized=list(map(str, tensor)))


def obstruction(p, X):
    assert not bracket(p, p) and not bracket(p, X) and not bracket(X, X)
    col = P.sparse_column
    orbit = [col(P.lie_derivative(v, p)) for v in lie] + [col(p)]
    jac = [bracket(p, v) for v in E]
    D = L.Span()
    rel = {}
    for i, column in enumerate(jac):
        if not D.add(column, i)[0]:
            rel[i] = D.relations[-1]
    y = rel[93]
    z = rel[120].copy()
    L.accumulate(z, y, F(-3, 2))
    Y, Z = V.combine(y, E), V.combine(z, E)
    assert not bracket(p, Y) and not bracket(p, Z)
    coeff = [z]
    for j in (1, 2):
        rem, u = D.solve(bracket(X, V.combine(coeff[-1], E)))
        assert not rem
        w = {i: -v for i, v in u.items()}
        if j == 1:
            L.accumulate(w, y, F(1, 2))
        else:
            L.accumulate(w, y, F(3, 8))
        coeff.append(w)
    kernel = [z]
    for i in (1, 2):
        v = coeff[i].copy()
        L.accumulate(v, coeff[i-1], F(-3, 4))
        kernel.append(v)
    tensors = [V.combine(v, E) for v in kernel]
    for j in (1, 2):
        row = bracket(p, tensors[j])
        L.accumulate(row, bracket(X, tensors[j-1]), 1)
        assert not row
    assert not bracket(X, tensors[2])
    tangent = orbit + [col(X), col(Y), col(Z)]
    quadrics = [bracket(X, Y), bracket(Y, Y), bracket(Y, Z), bracket(Z, Z)]
    tests = dict(
        G=ranks(orbit[:-1]),
        H=ranks(orbit),
        family=ranks(tangent[:-2]),
        tangent=ranks(tangent),
        frame=ranks(tangent + [col(E[i]) for i in D.selected]),
        Jacobi=ranks(jac),
        obstruction=ranks(jac + quadrics),
    )
    assert [v["rank"] for v in tests.values()] == [14, 14, 15, 17, 126, 109, 113]
    return dict(**tests, Y=encode(y), Z=list(map(encode, kernel)),
                kernel_identity=True)


def orbits():
    K0 = S.symbols("k0:4")
    m, n = S.symbols("m0:3"), S.symbols("n0:3")
    scale = S.Symbol("scale")

    def sym(v):
        return S.Matrix([[v[0], v[1]], [v[1], v[2]]])

    U = sym(chart)
    K = S.Matrix(2, 2, K0)
    W = K*U + U*K.T + sym(m) - U*sym(n)*U
    velocity = S.Matrix([W[0, 0], W[0, 1], W[1, 1]])
    jac = velocity.jacobian(chart[:3])
    hor = tensor[:3, :3]
    eq = (sum((velocity[i]*hor.diff(s) for i, s in enumerate(chart[:3])),
              S.zeros(3)) - jac*hor - hor*jac.T + scale*hor)
    coeffs = [k for p in eq for k in S.Poly(p, a, b, c).coeffs()]
    mat, _ = S.linear_eq_to_matrix(coeffs, [*K0, *m, *n, scale])
    assert mat.rank() == 8
    assert mat*S.Matrix([K0[0], 0, 0, K0[3], m[0], 0, 0, 0, 0, 0,
                         2*K0[0]]) == S.zeros(len(coeffs), 1)
    weyl = S.Matrix([a-b**2/c, b/c, -1/c])
    jac = weyl.jacobian((a, b, c))
    image = jac*hor*jac.T
    assert S.cancel(image[0, 1] - 3*weyl[1]) == 0
    assert S.cancel(image[0, 2] - 4*weyl[2]) == 0

    s, u, v, r, p, q, k, l, tp = S.symbols("s u v r p q k l tp")
    check_transform(tensor, [a+s, b, c, d+4*s*b, e+4*s*c], tensor)
    action = [u**2*a, u*v*b, v**2*c, u*(r*d+p*a+q*b+k), v*(r*e+p*b+q*c+l)]
    jac = S.Matrix(action).jacobian(chart)
    rhs = tensor.subs(t, tp).subs(dict(zip(chart, action)), simultaneous=True)
    diff = (jac*tensor*jac.T - u**2*rhs).applyfunc(S.expand)
    assert S.expand(diff[2, 4] - 16*v**3*c**2*(r-u**2*v)) == 0
    diff = diff.subs(r, u**2*v)
    assert S.expand(diff[1, 3] - u**2*(v*b*p + u**2*v**2*t - tp)) == 0
    diff = diff.subs({p: 0, tp: u**2*v**2*t})
    assert S.expand(diff[0, 3] + u**3*(2*q*b + k)) == 0
    diff = diff.subs({q: 0, k: 0})
    assert S.expand(diff[0, 4] - 2*u**2*v*l) == 0
    diff = diff.subs(l, 0)
    assert S.expand(diff[3, 4] - 12*u**3*v*b*(u**2*v**2 - 1)) == 0
    for sign in (-1, 1):
        assert diff.subs(v, sign/u).applyfunc(S.cancel) == S.zeros(5)
    return dict(horizontal_rank=8, scalar="u^2", components=["uv=1", "uv=-1"])


def evaluation():
    pf = pfaffians(tensor)
    assert list(map(S.factor, pf[3:])) == [0, 4*c*t]
    swap = T.CAP.linear(S.Matrix([[0, 1], [1, 0]]), 1)
    moved = swap*tensor*swap.T
    M = T.CAP.matrix([0, 4*c, 0, 16*c*c, 0, 0, t, 0,
                      d - 6*a*b + (2*b*e-2*b*t-3*b**3)/(4*c), 0])
    M[3, 4] = 4*c*M[2, 4] - 12*b
    M[4, 3] = -M[3, 4]
    g = S.Matrix([[1, 0], [-moved[1, 2]/moved[0, 2], 1]])
    rot = T.CAP.linear(g, 1)
    first = rot*moved*rot.T
    shear = T.CAP.shear(first[2, 3]/first[0, 2], -first[0, 4]/first[0, 2])
    assert (shear*first*shear.T - M).applyfunc(S.cancel) == S.zeros(5)
    return dict(pfaffians=list(map(str, pf)), normalized=list(map(str, M)))


def geometry():
    r = e - 4*a*c - (t-12)*b**2/(2*t)
    h = r**2/c
    w = d - 4*a*b
    A = a - b*w/t
    coordinates = [b, w/t, -A/(2*r), r, h]
    jac = S.Matrix(coordinates).jacobian(chart)
    target = S.zeros(5)
    target[0, 1] = target[2, 3] = 1
    target[1, 0] = target[3, 2] = -1
    assert (jac*tensor*jac.T - target).applyfunc(S.cancel) == S.zeros(5)
    linear = S.Matrix([a, b, w, c, e - 4*a*c]).jacobian(chart)
    simplified = T.CAP.matrix([
        -b, w, t, -4*c, -2*(e - 4*a*c), 0, 0, 0, b*(12-t), 0,
    ])
    assert (linear*tensor*linear.T - simplified).applyfunc(S.expand) == S.zeros(5)
    zero = [b, a/b, b*w, (e-4*a*c)/(12*b**2), c/b**4]
    J = S.Matrix(zero).jacobian(chart)
    assert (J*tensor.subs(t, 0)*J.T - target).applyfunc(S.cancel) == S.zeros(5)
    return dict(generic=list(map(str, coordinates)), at_zero=list(map(str, zero)))


def compute():
    p, X = V.combine(base, E), V.combine(direction, E)
    return dict(
        base=encode(base), X=encode(direction),
        normalization=normalize(p, X), obstruction=obstruction(p, X),
        orbits=orbits(), evaluation=evaluation(), Darboux=geometry(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print("PASS: the second quintic component, the Z3 germ and the full line action")
