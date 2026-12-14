#!/usr/bin/env python3
"""Five-dimensional positive fibre components of C^{E,2}_{16} over q*."""

from argparse import ArgumentParser
import json

import flint
import sympy as S
from verify_fivefold_qstar_rank_one import P, Q, V, rank, restore
from verify_fivefold_qstar_omega18 import matrix_from_lie

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_e2_five.json")
CTX = flint.fmpq_mpoly_ctx.get(("a", "b", "e", "r", "l"))
AT = ((1, 2, 3, 4, 2), (1, 2, 5, 3, 1))


def central():
    a, b, e, r, l = CTX.gens()
    z = [CTX.constant(0)] * 29
    z[0], z[3], z[15], z[16] = a, b, e, r
    z[1], z[2], z[9] = l * e, -l * r, -2 * a
    z[4], z[11], z[12] = -r, e, 2 * r
    z[22] = 2 * a * b - 4 * (l + 1) * e * r
    z[24] = -4 * e * r
    return z


def side():
    a, d, s, t, h = CTX.gens()
    z = [CTX.constant(0)] * 29
    e = s * t
    r = -(2 * a + d) * s / 2
    u, v, b = e - t**2, (2 * a + d) * t - r, d + 2 * e * t
    z[0], z[3], z[15], z[16] = a, b, e, r
    z[1], z[2], z[9] = u, v, d
    z[4], z[11], z[12] = -r, e, 2 * r
    z[17], z[19], z[20] = CTX.constant(1), s, t
    z[24] = -2 * e * r
    z[22] = -b * d + 4 * u * r + 4 * z[24]
    z[27] = b * s
    return [p * h ** (1 + int(i >= 22)) for i, p in enumerate(z)]


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    _, _, _, lie = Q.C.C.chart_model()
    return [check(model, lie, z, at) for z, at in zip((central(), side()), AT)]


def check(model, lie, z, at):
    pos = [p for w in range(2, 6) for p in model["equations"][w]]
    assert len(pos) == 137 and all(not p.compose(*z) for p in pos)
    point = [p(*at) for p in z]
    columns = [
        {i: p.derivative(j)(*point) for i, p in enumerate(pos)} for j in range(29)
    ]
    _, positive = rank(columns, 24)
    coef = restore(model, z)
    E = model["E"]
    tensor = V.combine(coef, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    sample = V.combine({k: p(*at) for k, p in coef.items()}, E)
    jac = [P.sparse_column(P.linearized(sample, e)) for e in E]
    _, full = rank(jac, 110)

    action = [P.sparse_column(P.lie_derivative(u, sample)) for u in lie]
    ker, g_orbit = rank(action, 13)
    action.append(P.sparse_column(sample))
    _, h_orbit = rank(action, 14)
    for j in range(5):
        velocity = {k: p.derivative(j)(*at) for k, p in coef.items()}
        action.append(P.sparse_column(V.combine(velocity, E)))
    _, combined = rank(action, 16)

    A, B = [matrix_from_lie(row) for row in ker.relations]
    assert A * B == B * A
    assert A**3 == A and (B - S.eye(5)) * (B + 4 * S.eye(5)) == S.zeros(5)
    assert A.trace() == B.trace() == 0
    assert (A**2).trace() == 4 and (B**2).trace() == 20
    return dict(
        family=list(map(str, z)),
        sample=list(at),
        point=list(map(str, point)),
        positive=positive,
        phi_sha256=Q.digest_polynomials(
            coef.get(j, CTX.constant(0)) for j in range(126)
        ),
        full=full,
        g_orbit=g_orbit,
        h_orbit=h_orbit,
        stabilizer=[Q.C.encode(row) for row in ker.relations],
        combined=combined,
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
    print("PASS: 5-dimensional positive components, E2 saturation and torus")
