#!/usr/bin/env python3
"""Recover a smooth chart of the special evaluation fibre of the s-zero component."""

from argparse import ArgumentParser
import json
import sympy as S

import verify_intrinsic_orbit_action as A
import verify_fivefold_s_zero_component as Z
import verify_fivefold_qstar_degenerations as G

CERTIFICATE = Z.CERTIFICATE.with_name("fivefold_qstar_z_chart.json")


def compute():
    t, a, b, c, d, u = Z.PARAMETERS
    values, g, mul, v, h = G.examples(t + 1)[115]
    assert h == 4
    D = A.lie_action(5, S.diag(1, 1, 1, 0, 0)) + 2 * S.eye(126)
    T = A.lie_action(5, S.diag(1, -1, 0, -1, 1))
    assert T.is_diagonal() and D.is_diagonal()
    wt = [int(T[j, j] + 4 * D[j, j]) for j in range(126)]
    assert all(wt[j] == T[j, j] + 4 * D[j, j] for j in range(126))
    assert [j for j, r in enumerate(wt) if D[j, j] and r <= 0] == [115]
    assert [j for j in range(126) if not D[j, j]] == [
        103,
        105,
        106,
        108,
        109,
        110,
        122,
        123,
        124,
        125,
    ]
    fam = {
        j: S.cancel(z.subs({c: c * (t + 1), u: u * (t + 1)}, simultaneous=True))
        for j, z in Z.family().items()
    }
    sub = dict(zip(Z.PARAMETERS, [-1, 1, -S.Rational(1, 2), 2, -S.Rational(1, 2), 0]))
    E = S.eye(126)
    mats = []
    for j in fam:
        out = A.pullback(5, g.inv(), {j: 1})
        mats.append(
            sum(
                (mul * v ** D[k, k] * x * E[:, k] for k, x in out.items()),
                S.zeros(126, 1),
            )
        )
    B = S.Matrix.hstack(*mats)
    der = [S.eye(126)] + list(A.lie_actions(5))
    p = S.Matrix(list(fam.values()))
    assert all(z.is_polynomial(*sub) for z in p)
    f = B * p.subs(sub)
    assert {j: x for j, x in enumerate(f) if wt[j] <= 0 and x} == {
        103: -1,
        115: 1,
        125: 1,
    }
    T0 = S.Matrix.hstack(*[m * f for m in der], B * p.jacobian(list(sub)).subs(sub))
    order = sorted(range(126), key=lambda j: (wt[j], D[j, j], j))
    sel = [order[j] for j in T0[order, :].T.rref()[1]]
    cols = list(T0.rref()[1])
    assert sel == [
        122,
        124,
        105,
        123,
        103,
        125,
        115,
        106,
        108,
        113,
        110,
        48,
        85,
        116,
        83,
        29,
        119,
        32,
    ]
    U = S.zeros(T0.cols, 18)
    det = T0[sel, cols].det()
    assert det
    inv = T0[sel, cols].inv()
    for z, j in enumerate(cols):
        U[j, :] = inv[z, :]
    L = T0 * U
    assert L[sel, :] == S.eye(18)
    assert all(wt[j] >= wt[sel[r]] for j, r in L.todok())
    assert wt[109] == 3 and L[109, sel.index(83)] == 0
    free = [j for j in sel if D[j, j] and j != 115]
    assert free == [113, 48, 85, 116, 83, 29, 119, 32]
    assert [wt[j] for j in free] == [1, 2, 2, 2, 3, 4, 4, 6]

    # Evaluate the graph in the selected coordinates by H and six family velocities.
    def residue(k1, k2):
        X, Y = [
            sum((x * m for x, m in zip(hh, der) if x), S.zeros(126)) for hh in [k1, k2]
        ]
        l = S.symbols("l")
        o = p.subs(
            {
                x: y + k1[16 + j] * l + k2[16 + j] * l**2
                for j, (x, y) in enumerate(sub.items())
            }
        )
        y, z, w = [B * o.diff(l, k).subs(l, 0) / S.factorial(k) for k in [1, 2, 3]]
        q = z + X * y + X * (X * f) / 2
        b = (
            w
            + X * z
            + Y * y
            + (X * (X * y) + X * (Y * f) + Y * (X * f)) / 2
            + X * (X * (X * f)) / 6
        )
        return q, b

    def check(indices, cubic=False):
        vec = sum((S.eye(18)[:, sel.index(j)] for j in indices), S.zeros(18, 1))
        k1 = U * vec
        u2 = residue(k1, k1 * 0)[0]
        k2 = -U * u2[sel, :]
        r2 = u2 + T0 * k2
        assert r2[sel, :].is_zero_matrix
        result = dict(
            indices=indices,
            quadratic=str(r2[109]),
            source1=list(map(str, k1)),
            source2=list(map(str, k2)),
        )
        if cubic:
            u3 = residue(k1, k2)[1]
            r3 = u3 - L * u3[sel, :]
            assert r3[sel, :].is_zero_matrix
            result["cubic"] = str(r3[109])
        return result

    first = check([113], True)
    assert first["cubic"] == "0"
    tests = [first]
    for j in (48, 85, 116):
        single = check([j])
        pair = check([113, j])
        assert S.Rational(pair["quadratic"]) == S.Rational(
            first["quadratic"]
        ) + S.Rational(single["quadratic"])
        tests.extend((single, pair))
    return dict(
        rows=sel,
        columns=cols,
        determinant=str(det),
        weights=wt,
        free=free,
        lie_basis=[[[str(z) for z in r] for r in m.tolist()] for m in A.lie_basis(5)],
        initial=[str(z) for z in f],
        graph_linear_109=list(map(str, L[109, :])),
        tests=tests,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: special evaluation fibre chart at q_*+E115")
