#!/usr/bin/env python3
"""Three six-dimensional positive branches at x18 != 0 and rank D = 1."""

from argparse import ArgumentParser
from hashlib import sha256
import json

import flint
from verify_fivefold_qstar_omega18 import B, Q, P, V

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_rank_one.json")
CTX = flint.fmpq_mpoly_ctx.get(tuple("abcdef"))
AT = ((1, 2, 3, 4, 5, 6), (1, 1, 1, 1, 0, 0), (1, 2, 3, 4, 5, 6))


def graph(i):
    a, b, c, d, e, f = CTX.gens()
    if i == 0:
        a = -(b + f * f) / 2
    elif i == 1:
        e = f
    else:
        assert i == 2
        c = CTX.constant(0)
    z = [CTX.constant(0)] * 29
    z[0], z[9], z[15], z[17], z[19], z[20] = a, b, c, d, e, f
    z[18] = CTX.constant(1)
    z[1] = z[11] = c
    z[3] = b
    z[2] = z[4] = -c * f
    z[12], z[16] = 2 * c * f, c * f
    z[22] = -(b**2)
    z[27] = -(4 * a + b) * e + (2 * a + b) * f - 4 * c * d * f
    return z


def restore(model, z):
    coeff = {
        j: p.compose(*z) + int(j == 125) - int(j == 103)
        for j, p in model["coefficients"].items()
    }
    return {j: p for j, p in coeff.items() if p}


def rank(columns, expected):
    span, minor = B.O.compact_rank(columns)
    assert len(span) == expected
    return span, minor


def sample(i, model, lie):
    z = graph(i)
    for w in range(2, 6):
        assert all(not p.compose(*z) for p in model["equations"][w])
    coeff = restore(model, z)
    at, E = AT[i], model["E"]
    val = V.combine({j: p(*at) for j, p in coeff.items()}, E)
    assert not P.sparse_column(P.linearized(val, val))

    # Six directions in the 29 coordinates, including Euler scaling.
    point = [p(*at) for p in z]
    pos = [
        [p.derivative(j)(*point) for j in range(29)]
        for w in range(2, 6)
        for p in model["equations"][w]
    ]
    assert flint.fmpq_mat(pos).rank() == 23

    action = [P.sparse_column(P.lie_derivative(u, val)) for u in lie]
    action.append(P.sparse_column(val))
    # In the middle graph the smaller plane b=c=1, e=f=0 suffices.
    directions = (0, 3) if i == 1 else tuple(j for j in range(6) if j != (0, 4, 2)[i])
    for j in directions:
        velocity = {k: p.derivative(j)(*at) for k, p in coeff.items()}
        action.append(P.sparse_column(V.combine(velocity, E)))
    _, actual = rank(action, 16)

    jac = [P.sparse_column(P.linearized(val, v)) for v in E]
    der, full = rank(jac, 109 if i == 1 else 110)
    result = dict(
        graph=list(map(str, z)),
        point=[str(p(*at)) for p in z],
        phi_sha256=Q.digest_polynomials(coeff.get(j, CTX.constant(0)) for j in range(126)),
        positive_rank=23,
        jacobi=full,
        parameters=directions,
        action_and_parameters=actual,
    )
    if i == 1:
        for v in der.relations:
            tangent = V.combine(v, E)
            square = P.sparse_column(P.linearized(tangent, tangent))
            if der.solve(square)[0]:
                _, minor = rank(jac + [square], 110)
                result["obstruction"] = dict(vector=Q.C.encode(v), augmented=minor)
                break
        assert "obstruction" in result
    return result


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    _, _, _, lie = Q.C.C.chart_model()
    return [sample(i, model, lie) for i in range(3)]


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
    print("PASS: three rank-one graphs and their 16-dimensional saturations")
