#!/usr/bin/env python3
"""Saturate the P6 transverse curve and normalize its orbits and evaluation."""
from argparse import ArgumentParser
import json
import sympy as S
from verify_fivefold_brho_constants import T
from verify_fivefold_omega8_tori import exact_pullback
from verify_fivefold_omega8_transverse import (
    CERTIFICATE as SOURCE, E, F, L, P, V, lie, verify,
)
from verify_fivefold_omega8_samples import raw, ranks


CERTIFICATE = SOURCE.with_name("fivefold_nonvertical_p6.json")
Q = T.CAP
a, b, c, d, e, r, x = S.symbols("a b c d e r x")
base = (a, b, c, d, e)
h = S.Rational(7, 16)
pairs = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4),
         (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def entries(U, x, R):
    return Q.matrix([
        a, 0, 3*c, a*(U*a-x), U*a*b, h-U*a*b,
        -U*b**2+x*c/2+2*e, -3*U*a*c, -3*U*b*c,
        2*U*a*e-h*U*b+R*(U*(a*c-b*b)-x*c+2*e),
    ])


def chart(row):
    tensor = V.combine({i: F(str(v)) for i, v in row.items()}, E)
    values = []
    for i, j in pairs:
        terms = P.entry(tensor, i, j)
        assert not any(m[5] for m in terms)
        values.append(sum(S.Rational(str(v))*S.prod(
            u**l for u, l in zip(base, m[:5])) for m, v in terms.items()))
    return Q.matrix(values)


def normalize():
    cert = verify("P6")
    assert cert == json.loads(SOURCE.read_text())["P6"]
    assert cert["c"] == "8/17" and cert["jacobi_rank"] == 111
    rows = [raw("P6")] + [{i: F(q) for i, q in cert[m]} for m in "XYZ"]
    point = {}
    for w, row in zip([F(25, 17), F(25, 17), F(-25, 34), F(1, 2)], rows):
        L.accumulate(point, row, w)
    tensor = V.combine(point, E)
    orbit = [P.sparse_column(P.lie_derivative(v, tensor)) for v in lie]
    orbit.append(P.sparse_column(tensor))
    evaluation = [{key: y for key, y in col.items() if not any(key[1])}
                  for col in orbit]
    report = ranks(evaluation)
    assert report["rank"] == 10

    frame = S.Matrix([[4, 1, 0, -1, -4], [8, -2, 0, 0, 0],
                      [0, 0, 8, 0, 0], [0, 16, 0, 0, 0],
                      [0, -8, 0, 8, 0]])/8
    pulled = [exact_pullback(frame, row) for row in rows]
    pi, X, Y, Z = [chart(row) for row in pulled]
    P0 = (pi+x*X-x**2*Y/2+x**3*Z/(2*(1+8*x/17)))/16
    U = 11-4*x
    R = (2*U**2+5*U-345)/(16*(2*U-39))
    shift = (2*U+7)/(4*U)
    k = (4*U**2-16*U+147)/(96*U)
    q = S.Rational(-13, 16)
    coords = S.Matrix([a-S.Rational(1, 4), b-shift, c-S.Rational(4, 3),
                       d+q*b, e+q*(c-S.Rational(4, 3))+k])
    derivative = coords.jacobian(base)
    target = entries(U, x, R).xreplace(dict(zip(base, coords)))
    assert (derivative*P0*derivative.T-target).applyfunc(S.cancel) == S.zeros(5)

    u, v, z = S.symbols("u v z")
    scaling = S.diag(u**2, u*v, v**2, 1, v/u)
    scaled = entries(1, 1, z/(u*v)).xreplace(dict(zip(base, scaling*S.Matrix(base))))
    assert (scaling*entries(u**3*v, u*v, z)*scaling.T-u*v*scaled).applyfunc(
        S.cancel) == S.zeros(5)
    return dict(evaluation=report, normalized_parameter=str(S.factor(R/x)),
                pulled=[{str(i): str(v) for i, v in row.items()} for row in pulled])


def stabilizer():
    z = S.symbols("z:16")
    K = S.Matrix(2, 2, z[:4])

    def sym(vs):
        return S.Matrix([[vs[0], vs[1]], [vs[1], vs[2]]])

    W = sym((a, b, c))
    m = sym(z[7:10])
    vel = K*W+W*K.T+sym(z[4:7])-W*m*W
    dz = (S.Matrix([[d, e]])*(z[10]*S.eye(2)+K.T-m*W)
          + S.Matrix([z[11:13]])*W+S.Matrix([z[13:15]]))
    vector = S.Matrix([vel[0, 0], vel[0, 1], vel[1, 1], *dz])
    jac = vector.jacobian(base)
    U = entries(1, 1, r)
    line = (sum((vector[i]*U.diff(v) for i, v in enumerate(base)), S.zeros(5))
            - jac*U-U*jac.T+z[-1]*U)
    eq = [co for i, j in pairs[:-1] for co in S.Poly(line[i, j], *base).coeffs()]
    matrix, rhs = S.linear_eq_to_matrix(eq, z)
    assert not matrix.has(r) and rhs.is_zero_matrix and matrix.rank() == 14
    kernel = [S.eye(16)[:, 5]+S.eye(16)[:, 11], S.eye(16)[:, 13]]
    for v in kernel:
        assert line.subs(dict(zip(z, v))).applyfunc(S.expand).is_zero_matrix
    return dict(size=list(matrix.shape), rank=14, kernel=[list(map(int, v)) for v in kernel])


def evaluation():
    # Normalize at b=d=0. The shear d -> d-a*b preserves F={b,d}.
    M = entries(1, 1, r).subs({b: 0, d: 0})
    shear = Q.shear(0, -a)
    X = (shear*M*shear.T).applyfunc(S.expand)
    target = Q.matrix([a, 0, 3*c, -a, 0, h, c/2+2*e-3*a*c, 0, 0,
                       -a*c/2+r*(a*c-c+2*e)])
    assert (X-target).applyfunc(S.expand) == S.zeros(5)
    A, C, D, f, g, J, l, w, nu, mu = S.symbols("A C D F G J l w nu mu")
    ep, hp = S.symbols("E H")
    before = Q.matrix([A, 0, C, D, ep, f, g, hp, -C*ep/A, J])
    trans = Q.shear(-ep/A, hp/C)
    normal = (trans*before*trans.T).applyfunc(S.cancel)
    assert normal[0, 2] == normal[0, 4] == normal[2, 3] == normal[2, 4] == 0
    T0 = Q.matrix([A, 0, C, D, 0, f, g, 0, 0, J])
    linear = Q.linear(S.diag(l, l*w), l*nu)
    Y = (mu/l**4*linear*T0*linear.T).applyfunc(S.cancel)
    inv = {nu: -w*A/D, mu: a/(w*A), w: -h*D/(a*f)}
    solve = lambda z: S.cancel(z.subs(list(inv.items())))
    assert [solve(Y[i, j]) for i, j in [(0, 1), (0, 3), (1, 3)]] == [a, -a, h]
    return dict(normalized=[str(X[i, j]) for i, j in pairs],
                target_shear=[str(normal[i, j]) for i, j in pairs],
                comparison=[str(Y[i, j]) for i, j in pairs],
                inverse={str(k): str(v) for k, v in inv.items()})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = dict(curve=normalize(), stabilizer=stabilizer(), evaluation=evaluation())
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: P6 transverse component, normalized orbits and rational evaluation inverse")
