#!/usr/bin/env python3
"""Fourteen points of tangent dimension 15 on three mixed curves.

Check their unobstructed branches or nilpotent directions, open orbits,
evaluation images, stabilizer calculations and orbit comparisons over Q.
"""

from argparse import ArgumentParser
import json
from math import gcd

import flint
import sympy as S

import verify_fivefold_mixed_smooth as M
import verify_fivefold_qstar_open_rays as R
from verify_fivefold_nonvertical_e5 import (
    A, E, F, P, at, bracket, col, evaluate, orbit, pfaffian, rank, t,
)

CERTIFICATE = M.CERTIFICATE.with_name("fivefold_jump_smooth.json")
e = M.e
q = S.Rational
I = S.eye(5)
U = e(3, 0) + e(4, 1) + e(2, 2) - e(0, 3) - e(1, 4)
N = e(1, 0) + e(0, 1) + e(2, 2) + e(3, 4) + e(4, 3)

# Euler coefficients for p(r)+w W+w^2 Z. Labels n1,n2,n3 have w^2=0.
DATA = {
    "1": ((8, 0), "-5", {9: 1}, {}),
    "2": ((8, 0), "-3/7", {2: 1}, {}),
    "3": ((8, 0), "-1/3", {22: 1, 1: "-1/2"}, {}),
    "4": ((8, 0), "3/5", {78: 1}, {}),
    "5": ((17, 1), "-1", {58: 1}, {}),
    "6": ((17, 1), "15/13",
          {102: 1, 54: "9/11", 34: "5/11", 64: "1/11", 70: "13/22", 97: "-2/11"}, {}),
    "7": ((17, 6), "-3/7", {30: 1, 17: -1, 25: "-1/2"}, {32: "-7/16"}),
    "8": ((17, 6), "1/11", {101: 1, 53: 9, 51: 7, 94: -5, 83: 10}, {}),
    "9": ((17, 6), "3", {73: 1, 37: "-1/8"}, {}),
    "E4": ((8, 0), "1/7", {26: 1}, {}),
    "q3": ((8, 0), "1",
           {75: 1, 43: 1, 68: "1/2", 73: "-1/2"}, {78: "-1/4"}),
    "n1": ((8, 0), "-1/5", {31: 1, 5: "-1/2", 21: 1}, {}),
    "n2": ((8, 0), "1/3",
           {67: 1, 14: "-5/6", 47: 1, 42: 1, 27: "-2/3", 35: "-1/6"}, {}),
    "n3": ((8, 0), "3", {76: 1, 58: -1, 18: -1}, {}),
}
GAMMA = {
    "1": "5/2", "2": "-7/2", "3": "-5/2", "4": "-1/2",
    "5": "-1/2", "6": "1", "7": "1/4", "8": "5/2", "9": "-1/2",
    "E4": "-1/2", "q3": "-1/2",
}


def point(i):
    key, r, w, z = DATA[i]
    row = M.specialize(M.FORMS[key], q(r), 1)
    assert not (set(row) & (set(w) | set(z))) and not (set(w) & set(z))
    return {k: q(c) for k, c in (row | w | z).items() if c}


def serialize(row):
    return {str(k): str(row[k]) for k in sorted(row) if row[k]}


def local(i):
    key, r, w, z = DATA[i]
    base = M.specialize(M.FORMS[key], t, 1)
    p = at(base, q(r))
    d = at(base, q(r), derivative=True)
    W = at(w)
    Z = at(z)
    assert not bracket(p, p) and not bracket(p, d) and not bracket(d, d)
    assert not bracket(p, W)
    G = orbit(p)
    J = [bracket(p, h) for h in E]
    obs = [bracket(d, W)]
    if i.startswith("n"):
        assert not z
        obs.append(bracket(W, W))
    else:
        assert not bracket(W, Z) and not bracket(Z, Z)
        b, c = bracket(p, Z), bracket(W, W)
        assert c == {k: -2*v for k, v in b.items()}
        assert at(point(i)) == P.badd(P.badd(p, W), Z)
    # The augmented minor includes the 111 independent Jacobi columns.
    augmented = rank(J+obs, 111+len(obs))
    assert augmented["cols"][111:] == list(range(126, 126+len(obs)))
    return dict(
        piece=list(key), r=r, W=serialize(w), Z=serialize(z),
        G=rank(G, 13), frame=rank(G+[col(d), col(W)], 15),
        augmented=augmented,
    )


def pfaffians(p):
    chart = flint.fmpq_mpoly_ctx.get(("a", "b", "c", "d", "e")).gens()
    m = {
        (i, j): sum(c*S.prod(x**k for x, k in zip(chart, a)) for a, c in poly.items())
        for (i, j), poly in zip(P.pairs, p) if j < 5
    }
    pf = []
    for k in range(5):
        a, b, c, d = [j for j in range(5) if j != k]
        pf.append((-1)**k * (m[a, b]*m[c, d] - m[a, c]*m[b, d] + m[a, d]*m[b, c]))
    assert any(pf)
    return pf


def evaluation(i, p, G):
    pf = pfaffians(p)
    psi = pf[0]*pf[4]**2 - pf[1]*pf[3]*pf[4] + pf[2]*pf[3]**2
    assert (not psi) == (i in ("2", "4", "E4"))
    vertical = all(not pfaffian(p, 0, 1, 2, j) for j in [3, 4])
    assert vertical == (not pf[3] and not pf[4]) == (i == "E4")
    expected = 8 if vertical else (9 if not psi else 10)
    return dict(vertical=vertical, psi_zero=not psi, evaluation=rank(evaluate(G), expected))


def torus(i):
    key, r, w, z = DATA[i]
    a, b, rho = S.symbols("a b rho")
    D = S.diag(a, b, rho, 1/a, 1/b)
    lam = b**2 if key[0] == 8 else a*b
    sub = {a: b**3} if key[0] == 8 else {rho: b**2/a}
    char = {
        "1": b**5*rho, "2": b**7/rho, "3": b**5/rho, "4": rho**2/b**2,
        "5": b/a, "6": b**(-4), "7": a/b**3, "8": 1/(a*b**3), "9": b**2/a**2,
        "E4": b**2/rho**2, "q3": rho/b,
    }[i]
    row = point(i)
    image = A.pullback(5, D, row)
    assert set(image) == set(row)
    weights = set()
    for k, v in row.items():
        d = 1 if k in w else (2 if k in z else 0)
        ratio = S.cancel(image[k]/(lam*v))
        assert not S.cancel(ratio.subs(sub) - char**d)
        if d == 0:
            weights.add(ratio)
    expected = {1, a/b**3} if key[0] == 8 else (
        {1, a*rho/b**2} if key[1] == 1 else {1, b**2/(a*rho)})
    assert weights == expected
    # Coordinates on the projective torus S_j: (lambda,h) is
    # (b^2,rho/b) or (a*b,b^2). Record the lattice index in each kernel.
    h = rho/b if key[0] == 8 else b**2
    powers = char.as_powers_dict()
    m = powers[b] + powers[rho] if key[0] == 8 else powers[b] - powers[a]
    assert m % 2 == 0
    i1, i2 = (int(m//2), int(powers[rho])) if key[0] == 8 else (int(powers[a]), int(m//2))
    assert S.cancel(lam**i1*h**i2 - char) == 0
    assert abs(i2) == (2 if i in {"4", "6", "7", "9", "E4"} else 1)
    assert gcd(i1, i2) == (2 if i in {"4", "6", "9", "E4"} else 1)
    X, _, _ = generators(i)
    for (j, k) in X.todok():
        z = S.cancel((D[j, j]/D[k, k]*lam).subs(sub))
        assert z in (1, char, 1/char)
    return dict(relative_character=str(char), coordinates=[i1, i2],
                G_components=abs(i2), H_components=gcd(i1, i2))


def generators(i):
    gamma = q(GAMMA[i])
    if DATA[i][0][0] == 8:
        a, b = q(-3, 2), q(-1, 2)
        X = M.X
        profile = [3, 2, 1]
    else:
        b = (gamma-1)/3
        a = -1-b
        X = M.Y + {"6": q(13, 11)*e(2, 4), "8": 11*e(2, 3)}.get(i, S.zeros(5))
        profile = [3, 1, 0] if i in ("6", "8") else [2, 0, 0]
    Y = S.diag(a, b, gamma, -a, -b)
    assert Y*X-X*Y == X
    assert [(X**j).rank() for j in range(1, 4)] == profile and X**4 == S.zeros(5)
    z = S.SparseMatrix(126, 1, {(k, 0): v for k, v in point(i).items()})
    assert A.lie_action(5, X)*z == S.zeros(126, 1)
    assert A.lie_action(5, Y)*z == -z
    return X, Y, profile


def opened(i):
    p = at(point(i))
    G = orbit(p)
    X, Y, profile = generators(i)
    return dict(
        point=serialize(point(i)), G=rank(G, 14), H=rank(G+[col(p)], 14),
        Jacobi=rank([bracket(p, h) for h in E], 112),
        X=[[h, k, str(v)] for (h, k), v in sorted(X.todok().items())],
        Y=list(map(str, Y.diagonal())), power_ranks=profile,
        **torus(i), **evaluation(i, p, G),
    )


def comparisons():
    w = e(0, 3) + e(1, 4)
    w -= w.T
    p, s = S.symbols("p s")
    L = I+p*e(2, 0)+s*e(2, 1)
    T = I+p*e(2, 0)+s*e(1, 4)
    D = S.diag(1, q(1, 18), 12, 1, 18)
    transform = U*N*(I+4*e(2, 3))*D
    for g in (U, N, L, T, transform):
        assert g.T*w*g == w
    r3 = {}
    for z in R.CURVE_COEFFICIENTS.values():
        for k, c in z.items():
            r3[k] = r3.get(k, 0) + q(str(c))
    assert A.pullback(5, transform, point("q3")) == {k: -6*v for k, v in r3.items() if v}
    assert generators("5") == generators("9")
    u, v = point("5"), point("9")
    u1, u2 = [A.pullback(5, g, u) for g in (L, N*L)]
    v1, v2 = [A.pullback(5, g, v) for g in (L, N*L)]
    assert u1[59] == u2[72] == 1 and 59 not in v and 72 not in v
    assert 72 not in u and 4 not in v and v2[4] == q(1, 8)
    assert u1[3] == -p and u1[24] == s and 3 not in u and 24 not in u
    assert v1[38] == s and 38 not in v and v1[10] == 2 and v1[13] == p+7
    assert M.C.W[10] == M.C.W[13]
    X, Y, _ = generators("6")
    assert U.inv()*X*U == -e(0, 4)-e(1, 3)+q(13, 11)*e(2, 1)
    assert U.inv()*Y*U == S.diag(1, 0, 1, -1, 0)
    b = A.pullback(5, U, point("6"))
    b1 = A.pullback(5, U*T, point("6"))
    assert b1[86] == -q(1, 13) and b1[88] == -q(11, 13)
    assert M.C.W[86] == M.C.W[88]
    assert b1[112] == p and b1[120] == s and 112 not in b and 120 not in b
    return dict(
        q3_matrix=[[str(c) for c in row] for row in transform.tolist()],
        q3_multiplier=-6, u=serialize(u1), swapped_u=serialize(u2),
        v=serialize(v1), swapped_v=serialize(v2), transformed_six=serialize(b1),
    )


def compute():
    expected = {
        (key, a) for key, vals in M.EXCEPTIONS.items()
        for a in vals[111].split() if a not in M.EXTRA[key]
    }
    assert len(DATA) == 14 and {(key, r) for key, r, _, _ in DATA.values()} == expected
    labels = [i for i in DATA if not i.startswith("n")]
    assert set(labels) == set(GAMMA)
    return dict(
        local={i: local(i) for i in DATA},
        opened={i: opened(i) for i in labels},
        comparisons=comparisons(),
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
    print("PASS: fourteen completed rings, eleven open orbits and nine new components.")
