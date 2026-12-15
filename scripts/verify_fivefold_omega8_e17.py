#!/usr/bin/env python3
"""Two polynomial Poisson surfaces through the Omega_8 samples E1 and E7.

Use stabilizer eigenvectors to find two transverse directions and exact
lifts in the weight-two space. Check the full Schouten bracket table and
the tangent dimensions both at the origin and at a point fixed by a torus.
"""

from argparse import ArgumentParser
import json

import sympy as S

from verify_fivefold_omega8_open import ranks
from verify_fivefold_omega8_samples import E, F, L, P, Q, V, lie, sample
import verify_intrinsic_orbit_action as A
from flint import fmpq_poly

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_e17.json")
col = P.sparse_column


def bracket(x, y):
    return col(P.linearized(x, y))


def encode(row):
    return [[i, str(v)] for i, v in sorted(row.items()) if v]


def span(columns):
    space = L.Span()
    for j, row in enumerate(columns):
        space.add(row, j)
    return space


def orbit(x):
    return [col(P.lie_derivative(field, x)) for field in lie]


def action(z, x):
    out = {}
    for i, c in z.items():
        L.accumulate(out, col(x) if i == 15 else col(P.lie_derivative(lie[i], x)), c)
    return out


def kernel(columns, basis):
    return [V.combine(row, basis) for row in span(columns).relations]


def lift(space, target):
    rem, row = space.solve(target)
    assert not rem
    return row


def frame(label):
    """The first two columns and their symplectic duals in Q(sqrt(3))."""
    r = S.sqrt(3)
    if label == "E1":
        u = (
            S.Matrix(
                [
                    [9, 9],
                    [18 - 3 * r, 18 - 9 * r],
                    [-61 + 15 * r, 27 + 37 * r],
                    [36 - 27 * r, -108 - 9 * r],
                    [-27 + 6 * r, 45 + 18 * r],
                ]
            )
            / 9
        )
        v = u.subs(r, -r)
    else:
        u = S.Matrix([[9, 9], [54, 45], [-1011, -908], [-972, -783], [-81, -99]]) / 9
        v = (
            S.Matrix([[0, 45], [45, 945], [-443, -8364], [1755, 32805], [-450, -7695]])
            / 45
        )
    om = S.zeros(5)
    om[0, 3] = om[1, 4] = 1
    om -= om.T
    pairing = (u.T * om * v).applyfunc(S.expand)
    assert pairing.is_diagonal()
    g = S.Matrix.hstack(u, S.eye(5)[:, 2], v * pairing.inv()).applyfunc(S.expand)
    assert (g.T * om * g - om).applyfunc(S.expand) == S.zeros(
        5
    ) and g.det().simplify() == 1
    return g


def pull(g, row):
    """Euler pullback over Q[r]/(r^2-3), using polynomial representatives."""
    r = S.sqrt(3)

    def poly(value):
        value = S.expand(value)
        a, b = value.subs(r, 0), value.coeff(r)
        assert value == a + b * r
        return fmpq_poly([F(str(a)), F(str(b))])

    cols, factor = A._pullback_data(5, g)
    assert factor == 1
    cols = [[(i, poly(c)) for i, c in column] for column in cols]
    basis = A.euler_indices(5)
    index = {key: i for i, key in enumerate(basis)}
    out = {}
    for i, c in row.items():
        for key, y in A._wedge_image(basis[i], cols, c).items():
            j = index[key]
            out[j] = out.get(j, 0) + y
    modulus = fmpq_poly([-3, 0, 1])

    def field(p):
        q = p % modulus
        return S.Rational(str(q[0])) + S.Rational(str(q[1])) * r

    return {i: z for i, p in out.items() if (z := field(p))}


def identify(label, x, coords):
    """Move a second smooth point to a known Poisson line up to the torus."""
    assert not bracket(x, x)
    jacobi = ranks([bracket(x, y) for y in E])
    assert jacobi["rank"] == 111
    g = frame(label)
    moved = pull(g, lift(coords, col(x)))
    if label == "E1":
        d = S.sqrt(3) - 2
        c = 48 + 32 * S.sqrt(3)
        # R_2(d) from the zero resonance family.
        line = {
            19: d,
            29: -8,
            45: d,
            52: -2 * d - 1,
            62: -d,
            77: 2 * d + 1,
            82: -1,
            93: 3 * d,
            95: 4 * d + 1,
        }
        j, ratio = 29, c
    else:
        t = S.Rational(5, 2)
        c = -6912
        # ell_1(t) from the four local branches.
        line = {
            19: 1,
            45: 2 * t - 1,
            52: 2 - t,
            62: -1,
            77: t - 6,
            82: 4 - t,
            93: 1,
            95: t - 4,
            103: 8,
        }
        j, ratio = 103, 8 * c
    assert {i: S.expand(v * (ratio if i == j else 1)) for i, v in moved.items()} == {
        i: S.expand(c * v) for i, v in line.items()
    }
    return dict(
        Jacobi=jacobi,
        frame=[[str(y) for y in z] for z in g.tolist()],
        pullback=encode(moved),
        scale=str(c),
        character_index=j,
        character_value=str(ratio),
    )


def verify(label):
    p = sample(label)
    h = orbit(p) + [col(p)]
    stabilizer = span(h).relations
    assert len(stabilizer) == 3
    a = stabilizer[0].copy()
    if label == "E7":
        a = stabilizer[1].copy()
        L.accumulate(a, stabilizer[0], F(15, 32))
    b = stabilizer[2]
    assert not action(a, p) and not action(b, p)

    # Intersect ker(a) with the eigenspaces of b, retaining the column order.
    fixed = kernel((action(a, z) for z in E), E)
    cols = [action(b, z) for z in fixed]
    spaces = []
    for j in range(3):
        rows = [row.copy() for row in cols]
        for row, z in zip(rows, fixed, strict=True):
            L.accumulate(row, col(z), -j)
        spaces.append(kernel(rows, fixed))
    d = [span(bracket(p, z) for z in w) for w in spaces]
    dims = [[len(w), len(m)] for w, m in zip(spaces, d, strict=True)]
    assert dims == (
        [[7, 4], [10, 8], [7, 7]] if label == "E1" else [[13, 9], [16, 14], [11, 11]]
    )

    k = [V.combine(row, spaces[0]) for row in d[0].relations]
    v = k[1] if label == "E1" else P.badd(k[2], k[1], F(-961, 15))
    x = V.combine(d[1].relations[0], spaces[1])
    gamma = F(1, 3) if label == "E1" else F(5, 18)
    t = bracket(x, x)
    assert t
    rhs0 = {i: -(gamma**2) * c for i, c in t.items()}
    y0 = V.combine(lift(d[2], rhs0), spaces[2])
    rhs1 = {i: 2 * gamma * c for i, c in t.items()}
    L.accumulate(rhs1, bracket(v, y0), -1)
    y1 = V.combine(lift(d[2], rhs1), spaces[2])

    # Full bracket table for p + alpha*v + 2*(alpha-gamma)*beta*x
    #                        + 2*beta**2*(y0 + alpha*y1).
    assert not bracket(p, p) and not bracket(p, v) and not bracket(p, x)
    assert not bracket(v, v) and not bracket(v, x)
    assert bracket(p, y0) == rhs0 and bracket(p, y1) == rhs1
    assert bracket(v, y1) == {i: -c for i, c in t.items()}
    assert not bracket(x, y0) and not bracket(x, y1)
    assert not bracket(y0, y0) and not bracket(y0, y1) and not bracket(y1, y1)

    coords = span(map(col, E))
    assert len(coords) == 126
    vectors = {
        name: encode(lift(coords, col(z)))
        for name, z in zip(("V", "X", "Y0", "Y1"), (v, x, y0, y1), strict=True)
    }
    differential = ranks(h + [col(v), col(V.combine({0: -2 * gamma}, [x]))])
    jacobi = ranks([bracket(p, z) for z in E])
    assert differential["rank"] == 15 and jacobi["rank"] == 111
    beta = F(52, 3) if label == "E1" else F(1638, 5)
    other = P.badd(P.badd(p, x, -2 * gamma * beta), y0, 2 * beta**2)
    return dict(
        gamma=str(gamma),
        A=encode(a),
        B=encode(b),
        fixed_dimension=len(fixed),
        weight_dimensions_and_ranks=dims,
        vectors=vectors,
        bracket_X_X_terms=len(t),
        origin=dict(H=ranks(h), differential=differential, Jacobi=jacobi),
        second_beta=str(beta),
        at_second_point=identify(label, other, coords),
    )


def compute():
    return {label: verify(label) for label in ("E1", "E7")}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: Omega_8 E1 and E7 lie in 15-dimensional torus components")
