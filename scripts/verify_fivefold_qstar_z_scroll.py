#!/usr/bin/env python3
"""Recover the degree-ten scroll in the positive model of C^z_18 at q_*.
Also verify the four-cut in the restricted positive model at its character-one ray.
"""

from argparse import ArgumentParser
import json
import flint
import sympy as S
import numpy as np
import verify_fivefold_qstar_positive as Q
import verify_fivefold_qstar_z_116 as Z
import verify_fivefold_qstar_extremes as E

CERTIFICATE = Z.CERTIFICATE.with_name("fivefold_qstar_z_scroll.json")
F = flint.fmpq
dCt = flint.fmpq_mpoly_ctx.get(tuple("abcde"))
g = dCt.gens()
Q0 = dCt.constant(0)


def mvals(M):
    out = [[] for _ in range(M.rows)]
    for (i, j), a in M.todok().items():
        out[i].append((j, F(str(a))))
    return out


def mat(M, V):
    return [sum((a * V[j] for j, a in row), Q0) for row in M]


def minus(A, B):
    return [x - y for x, y in zip(A, B)]


def add(A, B):
    return [x + y for x, y in zip(A, B)]


def scale(c, A):
    return [c * x for x in A]


def vec(v):
    return [F(str(x)) * (Q0 + 1) for x in v]


def chart():
    sub, p, der, B, f, T0, U, sel, wt = Z.chart_data()
    h = 18
    goals = [113, 85, 116, 83, 29]
    M = mvals(T0)
    V = mvals(U)
    O = [mvals(op) for op in der]
    t, a, b, c, d, u = list(sub)
    assert all(not any(U[j, :]) for j in [17, 18, 20])
    C = vec(B * p.diff(t).diff(c).subs(sub))
    U1 = vec(B * p.diff(t).diff(u).subs(sub))
    # Only the t,c,u parameters can move. Verify the quadratic expansion.
    inc = S.Matrix([x - sub[x] if x in (t, c, u) else S.Integer(0) for x in sub])
    assert S.simplify(
        p.subs({x: sub[x] for x in (a, b, d)})
        - p.subs(sub)
        - p.jacobian(list(sub)).subs(sub) * inc
        - inc[0]
        * (inc[3] * p.diff(t).diff(c).subs(sub) + inc[5] * p.diff(t).diff(u).subs(sub))
    ) == S.zeros(len(p), 1)
    # rs[r][k] records the order-k part of X^r/r! applied to the polynomial family.
    kh = [[]]
    target = [[Q0] * 126 for _ in range(h + 1)]
    target[0] = vec(f)
    rs = [[None] * (h + 1) for _ in range(h + 1)]
    rs[0][0] = vec(f)
    for k in range(1, h + 1):
        z = scale(sum((kh[j][16] * kh[k - j][19] for j in range(1, k)), Q0), C)
        z = add(z, scale(sum((kh[j][16] * kh[k - j][21] for j in range(1, k)), Q0), U1))
        tmp = z
        for r in range(1, k + 1):
            tot = [Q0] * 126
            for j in range(1, min(k, k - r + 2)):
                b1 = rs[r - 1][k - j]
                for xc, op in zip(kh[j], O):
                    if xc:
                        tot = add(tot, scale(xc, mat(op, b1)))
            rs[r][k] = scale(F(1, r), tot)
            tmp = add(tmp, rs[r][k])
        goal = [g[goals.index(j)] if j in goals and wt[j] == k else Q0 for j in sel]
        kk = mat(V, minus(goal, [tmp[j] for j in sel]))
        kh.append(kk)
        rs[0][k] = add(z, mat(M, [Q0] * 16 + kk[16:]))
        rs[1][k] = add(rs[1][k], mat(M, kk[:16] + [Q0] * 6))
        target[k] = add(tmp, mat(M, kk))
        assert [target[k][i] for i in sel] == goal
    return [target[r][j] if 0 <= r <= h else Q0 for j, r in enumerate(wt)]


def verify_cut(point, N1, basis):
    constant = [103, 105, 106, 108, 109, 110, 122, 123, 124, 125]
    restricted = [32, 48, 119, 115, 70, 67, 113, 69, 89, 100, 85, 116, 118]
    excluded = {5, 7, 17, 18, 6, 10, 14, 8, 19, 20}
    for j, row in enumerate(N1):
        if j not in excluded:
            assert not set(row).intersection(restricted)
    idx = constant + restricted
    raw = E.raw({"E": basis})
    J = raw[E.submat(raw)].astype(np.float32)
    y = np.zeros(126, np.float32)
    for j, c in point.items():
        y[j] = c % 31
    A = E.mm(J, y)
    assert not E.mm(A, y).any()
    A = np.vstack([A, np.eye(126, dtype=np.float32)[idx]])
    J = np.concatenate([J, np.zeros((len(idx), 126, 126), dtype=np.float32)])
    K, k = E.matrix(A).nullspace()
    assert k == 11
    witness = E.trial(J, E.arr(K)[:, :k], A, 4, 3)
    assert witness["hilbert"] == [1, 7, 6, 0]
    return witness


def compute():
    basis, D, q, df, N1, N2 = Q.local_basis()
    # Euler dilations are recovered by multiplying each coefficient of degree d by r^d.
    # The substitution acts on (z113,z85,z116,z83,z29) in the z115=1 chart.
    ctx = flint.fmpq_mpoly_ctx.get(tuple("rabpck"))
    r, a, b, p, c, k = ctx.gens()
    T = [a, b, c, 2 * a * b - p, b * c - k]

    def scale_polynomial(y, d):
        out = ctx.constant(0)
        for (i, j, l, m, n), x in y.to_dict().items():
            assert i + l + m + n <= d
            out += (
                x
                * r ** (d - i - l - m - n)
                * T[0] ** i
                * T[1] ** j
                * T[2] ** l
                * T[3] ** m
                * T[4] ** n
            )
        for exp in out.to_dict():
            assert exp[2] <= 2 * d and sum(exp) - exp[2] == d
        return out

    Y = [scale_polynomial(y, d) for y, d in zip(chart(), D)]
    z0 = ctx.constant(0)
    xs = [
        b * c - k,
        z0,
        z0,
        k - b * c,
        -a * b**2,
        b * b * p,
        b * b * c,
        b * b * k,
        r * b,
        k - b * b * r,
        b * k - b * b * c,
        p,
        b * b * a - 2 * b * p,
        -b * c,
        -b * k,
        p - a * b,
        b * b * a - b * p,
        a,
        r,
        c,
        c - b * r,
        p,
    ]
    assert [Y[i] for i in range(126) if D[i] == 0 and Y[i]] == [-1, 1]
    assert Y[103] == -1 and Y[125] == 1
    assert Y[115] == r and Y[70] == b * b * k
    for i, d in enumerate(D):
        if d == 1:
            assert Y[i] == sum(
                (row[i] * xs[j] for j, row in enumerate(N1) if i in row), z0
            )
    # Specialize [1:b] to [0:1] after homogenizing to degree 2d and take a=1.
    point = {
        j: int(y.to_dict().get((0, d, 2 * d, 0, 0, 0), 0))
        for j, (y, d) in enumerate(zip(Y, D))
    }
    point = {i: z for i, z in point.items() if z}
    assert point == {
        125: 1,
        103: -1,
        64: -1,
        90: 1,
        97: 1,
        102: 1,
        60: 1,
        63: 1,
        96: -1,
        59: -1,
    }
    witness = verify_cut(point, N1, basis)
    return dict(
        variables=list("rabpck"),
        coordinates=[[i, int(D[i]), str(y)] for i, y in enumerate(Y) if y],
        point=sorted(point.items()),
        cut=witness,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    output = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(output, indent=2) + "\n")
    else:
        assert output == json.loads(CERTIFICATE.read_text())
    print("PASS: scroll and restricted four-cut at the character-one ray")
