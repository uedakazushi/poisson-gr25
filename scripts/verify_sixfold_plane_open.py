#!/usr/bin/env python3
"""Plane 90, p0, p1 and p2. The fifteen new open orbits, their full extension
fibers, stabilizers, and all Poisson hyperplane schemes on the eight lifts.
"""

from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_plane_open as O
import verify_sixfold_cut_criterion as C
from verify_sixfold_plane_lower import P, matrix

DEST = C.DEST.with_name("sixfold_plane_open.json")
R = S.Rational
CASES = {
    "f2_10.1": [],
    "s0_0.6": [],
    "s0_2.1": [],
    "s0_2.2": [(R(-1, 4), 0)],
    "s0_2.3": [(R(-1, 4), 0)],
    "s0_3_6.0": [(R(-1, 4), R(-1, 2))],
    "s0_3_6.2": [(R(-1, 4), R(-1, 2))],
    "s1_1.2": [(R(1, 4), R(2487, 4))],
    "s1_1.3": [],
    "f0_1.0": [(R(35, 12), 0)],
    "f0_4.1": [],
    "f0_17.4": [],
    "f1_10.0": [],
    "f1_11.1": [],
    "f1_16.0": [(R(-7, 6), 42), (R(35, 6), -210)],
}


def points():
    """The section representatives, including the p2 specialization."""
    source = json.loads(O.DEST.read_text())["records"]
    for key, base, j, g in O.reduction():
        if key not in CASES:
            continue
        h, d, vals = O.data(base, j, g)
        assert d == 14 and (key == "f2_10.1" or source[key]["status"] == "component")
        if key == "f2_10.1":
            assert set(map(str, vals)) == {"d11", "rr", "ss", "x12"}
            vals = {x: S.Integer(int(str(x) in {"rr", "x12"})) for x in vals}
        q = {i: c for i, v in h.items() if (c := v.xreplace(vals))}
        assert len(O.span(O.raw({i: O.F(str(c)) for i, c in q.items()}))) == 14
        yield key, q


def finite_group(k, h):
    """Centralizer of the homothety torus in the point stabilizer on Y5."""
    M = O.matrix().xreplace({O.X[i]: h.get(i, 0) for i in O.I})
    if k[1] == "0":
        assert not O.match(M, O.swap(M))
        weights = []
        for row, l in O.lr(M).todok():
            i, j = O.PAIRS[row]
            weights.append(
                [
                    v[l] - v[i] - v[j]
                    for v in ([1] * 5, [1, 0, -1, 1, 0], [0, 0, 0, 1, 1])
                ]
            )
        H = O.fmpz_mat(weights)
        U, T = H.hnf(transform=True)
        assert T * H == U and abs(T.det()) == 1 and U.rank() == 3
        W = [[int(c) for c in row] for row in U.tolist()[:3]]
        order = {"s0_2.3": 2, "f0_1.0": 4}.get(k, 1)
        assert W == [
            [1, 0, 0],
            [0, 2 if order == 2 else 1, 3 if order == 4 else 0],
            [0, 0, 4 if order == 4 else 1],
        ]
        return dict(order=order, swap=False, hnf=W)
    x, y, t, z, r = S.symbols("x y t z r")
    a, b, c, d, e = O.base
    U = S.Matrix([2 * x * b, x * c, 0, x * (e - a) + y * b, -x * b + y * c]).jacobian(
        O.base
    )
    E = sum((U**i / S.factorial(i) for i in range(1, 5)), S.eye(5))
    assert U**5 == S.zeros(5)
    A = S.diag(1, t, t**2, 1 / t, 1) * E
    assert A * S.Matrix(O.CHARS[1]) == S.Matrix(O.CHARS[1])
    W = A * M * A.T - r * M.xreplace(dict(zip(O.base, A * S.Matrix(O.base))))
    eq = [v.as_numer_denom()[0] for v in O.lr(W) if v]
    gb = list(S.groebner(eq + [z * t * r - 1], z, x, y, t, r, order="lex", domain=S.QQ))
    X, Y = (
        (29 * (1 - t), R(2487, 2) * (t**2 - 1))
        if k == "s1_1.2"
        else (0, 18 * (1 - t**2))
    )
    assert gb == [z - t**2, x - X.expand() if X else x, y - Y.expand(), t**3 - 1, r - 1]
    return dict(order=3, ideal=list(map(str, gb)))


def tangent_hyperplane_matrix(q, V):
    N = [P.linear_combination(V, c) for c in zip(*P.vectors)]
    cols = []
    for L in P.plucker:
        col = []
        for j in range(6):
            d = P.add({}, P.mul(L, N[j]), -1)
            for i in range(6):
                p = P.entry(q, i, j)
                d = P.add(d, P.mul(P.diff(L, i), p), 5)
                d = P.add(d, P.mul(L, P.diff(p, i)), -1)
            col.append(d)
        cols.append(P.sparse_column(col))
    return matrix(cols)


def monic(M, z):
    fs = C.invariant_factors(M, domain=S.QQ[z])
    assert len(fs) == 10 and all(fs)
    return [S.Poly(f, z).monic().as_expr() for f in fs]


def skew(v):
    L = S.zeros(5)
    for (i, j), c in zip(P.plucker_pairs, v):
        L[i, j], L[j, i] = c, -c
    return L


def serialize(v, pairs):
    return {"".join(map(str, p)): str(c) for p, c in zip(pairs, v) if c}


def square_matrix(v):
    T = S.zeros(5)
    for (i, j), c in zip(P.labels, v):
        if c:
            assert i != j
            T[i, j] = c
    return T


def hyperplanes(k, q, rank):
    H = matrix([P.sparse_column(P.lie_derivative(F, q)) for F in P.vectors]).nullspace()
    t, s = S.symbols("t s")
    pencil = k.startswith("s0")
    assert len(H) == 1 + int(pencil)
    N = H[0] + H[1] if k == "s0_2.3" else H[0]
    assert serialize(N, P.labels) == (
        {"31": "1", "40": "1"} if k[1] == "0" else {"21": "-1", "30": "1"}
    )
    V = t * N
    out = {}
    if pencil:
        B = H[1]
        L = skew([int(p in [(0, 3), (1, 4)]) for p in P.plucker_pairs])
        L01 = skew([int(p == (0, 1)) for p in P.plucker_pairs])
        Z = square_matrix(B)
        assert Z**2 == S.zeros(5) and Z.T * L * Z == S.zeros(5)
        assert (
            Z.T * L + L * Z == (Z.T * L + L * Z)[0, 1] * L01 and (Z.T * L + L * Z)[0, 1]
        )
        assert Z * square_matrix(N) == square_matrix(N) * Z == S.zeros(5)
        V += s * B
    M = tangent_hyperplane_matrix(q, V)
    if pencil:
        # Project away the image of the coefficient of t.
        K = S.Matrix.hstack(*M.diff(t).T.nullspace()).T
        f = monic(K * M, s)
        assert f == [1] * 7 + [s] * 3
        out["projection"] = list(map(str, f))
        M = M.subs(s, 0)
    f = monic(M, t)
    roots = sorted(S.roots(f[-1], t))
    assert len(roots) == S.degree(f[-1], t)
    if pencil:
        assert f == [1] * 8 + [t - 1, S.expand((t - 1) * (t + 4))]
    else:
        assert f[:-1] == [1] * 9
    systems = {}
    for a in roots:
        vs = M.subs(t, a).nullspace()
        T = a * square_matrix(N)
        for v in vs:
            L = skew(v)
            assert T.T * L + L * T == S.zeros(5)
        systems[str(a)] = [serialize(v, P.plucker_pairs) for v in vs]
    ell = {"03": "1", "14": "1"}
    p01 = {"01": "1"}
    if pencil:
        g = (
            {"12": "-1/18", "13": "1"}
            if k.startswith("s0_2")
            else {"02": "-1", "03": "1", "04": "-1", "12": "1", "13": "-1", "14": "1"}
        )
        expected = {"-4": [g], "1": [p01, ell]}
    elif k == "s1_1.2":
        expected = {"-7/2": [{"04": "1"}], "-1": [ell], "3/2": [p01]}
    elif k == "f0_1.0":
        expected = {"-70/3": [{"13": "1"}], "-35/3": [ell], "35": [p01]}
    elif rank == 4:
        expected = {"-56/3": [{"12": "-1/18", "14": "1"}], "14/3": [ell], "28": [p01]}
    else:
        expected = {"-70/3": [ell], "35": [p01]}
    assert systems == expected
    return dict(
        out,
        lie=[serialize(h, P.labels) for h in H],
        smith=list(map(str, f)),
        systems=systems,
    )


def compute():
    doc = {}
    for k, h in points():
        a, b = C.action_matrix(h).nullspace()
        basis = C.encode_basis([a, b])
        assert basis == [
            {"0": {"34": "1"}, "1": {"24": "-1", "33": "1"}, "2": {"33": "1"}}[k[1]],
            {"22": "1"},
        ]
        (u, v), eq = C.residual(h, [a, b])
        gb = list(S.groebner(eq, u, v, order="lex", domain=S.QQ))
        pts = CASES[k]
        if not pts:
            assert gb == [1]
        elif len(pts) == 1:
            x, y = pts[0]
            assert gb == [u - x, v - y]
        else:
            assert gb == [u + v / 36, v**2 + 168 * v - 8820]
            assert len(pts) == len(set(pts)) == 2
            assert all(x + R(y, 36) == 0 and y**2 + 168 * y - 8820 == 0 for x, y in pts)
        info = dict(point=C.row_string(h), basis=basis, ideal=list(map(str, gb)))
        if pts:
            info["finite_group"] = finite_group(k, h)
        lifts = []
        for x, y in pts:
            q = C.combine(
                [(c, C.euler(i)) for i, c in h.items()]
                + list(zip(x * a + y * b, C.KERNEL))
            )
            assert not any(P.linearized(q, q))
            rank = 6 if x == R(35, 6) else 4
            pf = P.bivector_pfaffian(q)
            assert pf == (
                P.add({}, P.mul(C.ELL, P.mul(C.ELL, C.ELL)), R(-1715, 3))
                if rank == 6
                else {}
            )
            lifts.append(dict(u=str(x), v=str(y), rank=rank, **hyperplanes(k, q, rank)))
        doc[k] = dict(info, lifts=lifts)
    assert set(doc) == set(CASES)
    return doc


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--certificate", type=Path, default=DEST)
    args = ap.parse_args()
    assert __debug__
    payload = json.dumps(compute(), sort_keys=True, indent=2) + "\n"
    if args.write:
        args.certificate.write_text(payload)
    assert args.certificate.read_text() == payload
    print("PASS", args.certificate.name)
