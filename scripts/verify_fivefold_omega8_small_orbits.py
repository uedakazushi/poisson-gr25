#!/usr/bin/env python3
"""Two length-three orbit components of dimension 14 over Omega_8.

Restore the complete families, including a second chart meeting each
orbit. Compute the obstruction in the full Jacobi cokernel at kappa=2.
"""

from argparse import ArgumentParser
import json

import flint
from verify_fivefold_omega8_model import E, L, P, Q, V, lie, mirror, model, pfaffian
from verify_fivefold_omega8_open import SLOTS, ranks
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_small_orbits.json")
R = flint.fmpq_mpoly_ctx.get(("k", "r", "tau"))
k, r, tau = R.gens()
Z = R.constant(0)
AT = (2, 3, 0)


def restore(co, den, params):
    row = [Z] * 29
    row[28] = k
    for label, p in params.items():
        row[SLOTS[label]] = Z + p
    divisor = den.compose(*row)
    assert divisor(*AT)
    nums = [p.compose(*row) for p in co]
    assert all(not p % divisor for p in nums)
    values = {i: p // divisor for i, p in enumerate(nums) if p}
    pi = V.combine(values, E)
    assert not P.sparse_column(P.linearized(pi, pi))
    assert not any(pfaffian(pi, 0, 1, 2, j) for j in (3, 4))
    return values, pi


def encode(row):
    return {str(j): str(c) for j, c in sorted(row.items()) if c}


def families(j, co, den):
    T, p = restore(co, den, dict(h=1, n=j, A=r, a=-r / 2))
    m = j + 3
    explicit = {
        125: 1,
        122: 1,
        109: 1,
        103: -k,
        2: 3 * m**2,
        17: -j * m,
        25: m,
        28: m,
        29: -r / 2,
        30: m,
        32: (1 - j) * k + 2 * (j + 1),
        51: -1,
        53: j + 2,
        61: 2 * m,
        66: -3 * m,
        67: r,
        69: 1,
        83: j + 1,
        89: -j,
        94: 1,
    }
    assert T == {i: Z + c for i, c in explicit.items() if c}
    Q1, _ = restore(co, den, dict(q=tau, s=1, t=j, B=r, a=-r / 2))
    boundary = V.combine(
        {i: v.subs({2: 0}) for i, v in Q1.items() if v.subs({2: 0})}, E
    )
    assert not P.sparse_column(P.badd(mirror(p), boundary, -1))
    values = {i: v(*AT) for i, v in T.items() if v(*AT)}
    report = dict(
        T=encode(T),
        second_chart=encode(Q1),
        Jacobi_and_Pfaffians_zero=True,
        mirror_limit=True,
        sample=list(AT[:2]),
        sample_euler=encode(values),
    )
    return V.combine(values, E), report


def stabilizer(relations, j):
    n, m = relations
    assert not n.get(15) and m[15] == 1
    N = matrix_from_lie(n)
    M = matrix_from_lie({l: v for l, v in m.items() if l != 15})
    assert N.trace() == M.trace() == 0
    assert N.rank() == 2 and (N**2).is_zero_matrix
    assert M * N - N * M == N
    value = (M**2).trace()
    assert 5 * value == {4: 6, -1: 26}[j]
    return dict(
        lie=[encode(n), encode(m)],
        matrices=[[list(map(str, row)) for row in A.tolist()] for A in [N, M]],
        N_rank=N.rank(),
        M_square_trace=str(value),
        bracket_M_N="N",
    )


def sample(j, pi):
    orbit = [P.sparse_column(P.lie_derivative(v, pi)) for v in lie]
    orbit.append(P.sparse_column(pi))
    constants = [{row: p for row, p in col.items() if not any(row[1])} for col in orbit]
    jac = [P.sparse_column(P.linearized(pi, b)) for b in E]
    checks = dict(
        G=ranks(orbit[:-1]),
        H=ranks(orbit),
        evaluation=ranks(constants),
        Jacobi=ranks(jac),
    )
    assert [m["rank"] for m in checks.values()] == [14, 14, 8, 110]
    der = L.Span()
    for i, col in enumerate(jac):
        der.add(col, i)
    tangent = L.Span()
    for i, col in enumerate(orbit):
        tangent.add(col, i)
    stab = stabilizer(tangent.relations, j)
    normals = []
    rows = []
    for relation in der.relations:
        nt = V.combine(relation, E)
        if tangent.add(P.sparse_column(nt), 16 + len(normals))[0]:
            assert not P.sparse_column(P.linearized(pi, nt))
            normals.append(nt)
            rows.append(encode(relation))
    assert len(normals) == 2 and len(tangent) == 16
    source = orbit + [P.sparse_column(nt) for nt in normals]
    source.extend(P.sparse_column(E[i]) for i in der.selected)
    checks["full_source"] = ranks(source)
    assert checks["full_source"]["rank"] == 126
    pairs = [(0, 0), (0, 1), (1, 1)]
    brackets = [P.sparse_column(P.linearized(normals[a], normals[b])) for a, b in pairs]
    checks["Jacobi_plus_three_brackets"] = ranks(jac + brackets)
    assert checks["Jacobi_plus_three_brackets"]["rank"] == 113
    return dict(
        **checks, stabilizer=stab, normal_euler=rows, image_preimages=der.selected
    )


def compute():
    _, co, den = model()
    reports = {}
    for j in [4, -1]:
        pi, report = families(j, co, den)
        reports[str(j)] = dict(**report, **sample(j, pi))
    return reports


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print("PASS: two distinct 14-dimensional Omega_8 orbits of generic length three.")
