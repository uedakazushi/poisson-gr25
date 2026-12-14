#!/usr/bin/env python3
"""The two seven-dimensional components of the positive q_* fibre.

The six-section is that of verify_fivefold_qstar_six_section.py. Work in
113 Euler directions for the positive model, and 126 for the full scheme.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from argparse import ArgumentParser
from hashlib import sha256
import json
import numpy as np
import flint

import verify_fivefold_qstar_extremes as E
import verify_fivefold_qstar_five_section as Five
import verify_fivefold_qstar_slope_two as W
from verify_fivefold_qstar_six_rays import S, mm, matrix, arr, section, recover
from verify_fivefold_qstar_omega18 import Q, P, V

CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_max_fiber.json")


def positive(model):
    directions = (
        [{i: 1} for i in model["derivative"].selected] + model["N1"] + model["N2"]
    )
    U = np.zeros((126, 113), np.float32)
    for j, col in enumerate(directions):
        for i, v in col.items():
            assert model["weights"][i] > 0
            U[i, j] = S.residue(v)
    assert matrix(U).rank() == 113
    return U


def curve(J, U, Jpos, coeff):
    F = [recover(coeff, section.curve(i)) for i in range(3)]
    assert not ((F[2] - 2 * F[1] + F[0]) % 31).any()
    assert all(not mm(mm(J, f), f).any() for f in F)
    A = W.to_poly([mm(mm(J, x), U) for x in (F[0], (F[1] - F[0]) % 31)])
    h, K = W.herm(W.trans(A, 113))
    g, Z = W.herm(A)
    assert len(K) == 8 and len(Z) == 345
    assert g == W.poly(0, 0, 25)
    # These bases are parts of unimodular matrices. Append 13 zero
    # coordinates for the fixed-width multiplication in projected().
    _, _, _, quadrics, pairs = W.projected(K, Z, Jpos[:450], 2, 15)
    rows, mon = W.times(W.to_poly(quadrics), pairs, 2)
    v, V0 = W.herm(rows, False)
    assert len(rows) - len(V0) == len(mon) == 4 and v == W.poly(10)
    return dict(
        pivot_products=list(map(W.packed, [h, g, v])),
        kernel_degree=W.deg(K),
        left_degree=W.deg(Z),
        seed=15,
        cubic_rank=4,
    )


def points(J, U, Jpos, coeff):
    results = []
    for idx, x in enumerate(section.POINTS + [section.curve(0)]):
        f = recover(coeff, x)
        A = mm(J, f)
        assert not mm(A, f).any()
        # Add 13 independent linear equations on dummy variables.
        B = np.pad(mm(A, U), ((0, 13), (0, 13)))
        B[-13:, -13:] = np.eye(13)
        K, k = matrix(B).nullspace()
        assert k == [13, 13, 13, 5, 5, 7, 7, 8, 6, 10][idx]
        item = dict(tangent=k)
        if idx in (0, 1, 2, 6, 7, 9):
            t = E.trial(
                Jpos,
                arr(K)[:, :k],
                B,
                6,
                6,
                seed=16 if idx == 7 else 15,
                target=int(idx == 9),
            )
            assert (
                t["hilbert"]
                == {
                    0: [1, 7, 16, 1, 0],
                    1: [1, 7, 11, 2, 1, 0],
                    2: [1, 7, 11, 2, 1, 0],
                    6: [1, 1, 0],
                    7: [1, 2, 1, 0],
                    9: [1, 4, 6, 1],
                }[idx]
            )
            item["hilbert"] = t["hilbert"]
            item["cut_sha256"] = sha256(
                json.dumps(t, sort_keys=True).encode()
            ).hexdigest()
        results.append(item)
    return results


def two_curves(J, U, coeff):
    V0 = flint.nmod_mat([[pow(s, j, 31) for j in range(5)] for s in range(5)], 31)

    def coefficients(i):
        F = np.stack([recover(coeff, Five.curve(i, s)) for s in range(5)])
        return arr(V0.inv() * matrix(F))

    M = np.stack([mm(mm(J, f), U) for f in coefficients(1)], axis=-1)
    d1 = Five.smith(M, 106)
    assert all(len(u) == 1 for u in d1)
    assert matrix(mm(mm(J, recover(coeff, Five.curve(0, 0))), U)).rank() == 106
    d2 = Five.smith(mm(J, coefficients(2).T), 110)
    assert all(len(v) == 1 for v in d2[:-1])
    assert flint.nmod_poly(d2[-1], 31) == d2[-1][-1] * flint.nmod_poly([18, 1], 31) ** 2
    f = recover(coeff, Five.curve(2, 13))
    A = mm(J, f)
    K, k = matrix(A).nullspace()
    assert k == 17
    cut = E.trial(J, arr(K)[:, :k], A, 16, 4)
    assert cut["hilbert"] == [1, 1, 0]
    return dict(gamma_1=d1, infinity_positive_rank=106, gamma_2=d2, exception=cut)


def orbit(model, J):
    E0, _, _, lie = Q.C.C.chart_model()
    ctx = flint.fmpq_mpoly_ctx.get(tuple("abcdeuv"))
    a, b, c, d, e, u, v = ctx.gens()
    z = [ctx.constant(0) for i in range(29)]
    for i, w in zip(
        (0, 1, 2, 3, 9, 15, 16, 11, 4, 12, 22),
        (a, b, c, d, e, u, v, u, -v, 2 * v, -d * e),
    ):
        z[i] = w
    rr = {
        i: f.compose(*z) + int(i == 125) - int(i == 103)
        for i, f in model["coefficients"].items()
    }
    tensor = V.combine({i: f for i, f in rr.items() if f}, E0)

    def constant(T):
        return {k: w for (k, t), w in P.sparse_column(T).items() if not any(t[:5])}

    cols = [constant(P.lie_derivative(X, tensor)) for X in lie] + [constant(tensor)]
    indices = sorted(set().union(*cols))
    pivots = [0, 4, 8, 9, 12, 14]
    assert len(indices) == 8
    C = [[col.get(i, ctx.constant(0)) for col in cols] for i in indices]
    for i, j, w in [(2, 3, u - b), (6, 1, c + v)]:
        assert C[i] == [w * int(k == j) for k in range(len(cols))]
    sub = [[row[j] for j in pivots] for i, row in enumerate(C) if i not in (2, 6)]
    assert all(w.total_degree() <= 0 for row in sub for w in row)
    at = (1, 1, -3, 2, 3, 1, 3)
    det = flint.fmpq_mat([[w(*at) for w in row] for row in sub]).det()
    assert det
    f = np.array([S.residue(rr[i](*at)) for i in range(126)], np.float32)
    assert not mm(mm(J, f), f).any() and matrix(mm(J, f)).rank() == 108
    return dict(rows=indices, columns=pivots, det=str(det), point=at, rank=108)


def compute():
    model = section.reconstruct()
    full = E.raw(model)
    J = full[E.submat(full)].astype(np.float32)
    assert J.shape == (450, 126, 126)
    coeff = [
        {
            tuple(map(int, k)): S.residue(v)
            for k, v in model["coefficients"][i].to_dict().items()
        }
        for i in range(126)
    ]
    assert all(sum(d * e for d, e in zip(section.D, k)) <= 4 for r in coeff for k in r)
    U = positive(model)
    R = mm(mm(J, U).transpose(0, 2, 1), U)
    R = np.pad(R, ((0, 13), (0, 13), (0, 13)))
    return dict(
        prime=31,
        sha256_full=sha256(full.tobytes()).hexdigest(),
        euler_orbit=orbit(model, J),
        six_curve=curve(J, U, R, coeff),
        six_points=points(J, U, R, coeff),
        five=two_curves(J, U, coeff),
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
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: maximal positive fibre, five-section and orbit rank")
