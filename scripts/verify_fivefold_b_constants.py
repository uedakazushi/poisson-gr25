#!/usr/bin/env python3
"""Two evaluation hypersurfaces on smooth orbit components of dimension fourteen.

The proof of geometric integrality uses a parametrization over the algebraic
closure of the generic field. Check all the rational formulas over Q.
"""

from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import json
import sympy as S
from verify_fivefold_nonvertical_e5 import E, F, P, V, curve, t
from verify_fivefold_brho_constants import T, pfaffians, cubic
from verify_fivefold_ef_constants import decic

DEST = Path(__file__).resolve().parents[1] / "certificates/fivefold_b_constants.json"
a, b, c, d, e, s = S.symbols("a b c d e s")
chart = a, b, c, d, e
A, B, C, D, E0, F0, G, H, I, J = S.symbols("A B C D E F G H I J")
U = [A, B, C, D, E0, F0, G, H, I, J]
CAP = T.CAP


def check_equation():
    symbols, phi, forms = decic()
    assert list(symbols) == U[:-1]
    m, r, delta = [
        S.sympify(forms[k], locals={str(x): x for x in U})
        for k in ["minus_determinant", "minus_resultant", "horizontal_discriminant"]
    ]
    psi = cubic(pfaffians(CAP.matrix(U)))
    chi = S.expand(delta**2 * psi + 4 * phi + 8 * (r - delta * m) ** 2)
    assert S.Poly(chi, *U).total_degree() == 10
    assert chi.subs(dict(zip(U, [1, 0, 0, 0, 0, 0, 0, 0, 1, 0]))) == 16
    rows = []
    for k, power, f in [(-1, 2, psi), (3, 6, chi)]:
        f0 = S.expand(f.subs({A: 0, C: 0, E0: 0, H: 0}))
        assert (
            S.expand(
                f0
                - B**power
                * (
                    (D * G + k * F0**2) * (I * F0 + k * G**2)
                    - F0 * G * (B * J + F0 * G)
                )
            )
            == 0
        )
        xx, yy, zz, ww, hh = S.symbols("x y z w h")
        f1 = f0.subs({B: 1, D: xx, F0: yy, G: zz, I: ww, J: hh})
        assert f1.subs({xx: 0, yy: 1, zz: 1, ww: 0, hh: 0}) == k * k - 1
        assert not f1.subs({yy: 0, zz: 0})
        assert S.hessian(f1, [yy, zz]).subs({yy: 0, zz: 0}).det().factor() == -(
            (xx * ww - hh) ** 2
        )
        rows.append(
            dict(
                k=k,
                normal_form=str(f0),
                terms=len(S.Poly(f, *U).terms()),
                sha256=sha256(str(S.expand(f)).encode()).hexdigest(),
            )
        )
    return rows


def mat(y, extra):
    q = V.combine(
        {i: F(str(S.sympify(u).subs(t, y))) for i, u in curve()[0].items()} | extra, E
    )
    M = S.zeros(5)
    for (i, j), p in zip(P.pairs, q):
        if j < 5:
            M[i, j] = S.factor(
                sum(
                    S.Rational(str(z)) * S.prod(x**n for x, n in zip(chart, m))
                    for m, z in p.items()
                )
            )
            M[j, i] = -M[i, j]
    return M


def compare():
    data = []
    for k, v, extra, alpha, beta, y0, jac in [
        (
            -1,
            S.Rational(-144, 11),
            {122: F(1)},
            S.Rational(1, 2),
            S.Rational(320, 11),
            -(s**3),
            -32000 * s**3 / 121,
        ),
        (
            3,
            S.Rational(-48, 7),
            {108: F(1), 29: F(-49, 50)},
            2,
            S.Rational(640, 7),
            s,
            6400 * s**3 / 49,
        ),
    ]:
        M = mat(v, extra)
        assert not M[0, 2] and M[1, 2] * alpha * a == M[0, 1] * c
        g = S.Matrix([[s, 1], [-s, 1]])
        L = CAP.linear(g, 1)
        N = L * M.subs(c, -alpha * a * s**2) * L.T
        B0 = beta * a * s**3
        sh = CAP.shear(N[2, 3] / B0, -N[0, 4] / B0)
        R = (sh * N * sh.T).applyfunc(S.factor)
        x, w, h = R[0, 3], R[2, 4], R[3, 4]
        assert R == CAP.matrix([0, B0, 0, x, 0, y0, -y0, 0, w, h])
        assert S.Poly(x, d, e).total_degree() == S.Poly(w, d, e).total_degree() == 1
        assert S.factor(S.Matrix([x, w]).jacobian([d, e]).det()) == jac
        assert S.cancel((x - k * y0) * (w + k * y0) - B0 * h + y0**2) == 0
        data.append(
            dict(
                parameter=str(v),
                extra={str(i): str(z) for i, z in extra.items()},
                B=str(B0),
                F=str(y0),
                D=str(x),
                I=str(w),
                J=str(h),
                det=str(jac),
            )
        )
    r, u, l = S.symbols("r u l")
    M = CAP.matrix([0, B, 0, D, 0, F0, G, 0, I, J])
    L = CAP.linear(S.diag(r, r * u), l)
    assert L * M * L.T == CAP.matrix(
        [
            0,
            B * r**4 * u**2,
            0,
            D * l * r**3,
            0,
            F0 * l * r**3 * u,
            G * l * r**3 * u**2,
            0,
            I * l * r**3 * u**3,
            J * l**2 * r**2 * u,
        ]
    )
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = dict(equations=check_equation(), parametrizations=compare())
    if args.write:
        DEST.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert json.loads(DEST.read_text()) == doc
    print("PASS: sextic, decic and evaluation fibers.")
