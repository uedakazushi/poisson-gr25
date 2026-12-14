#!/usr/bin/env python3
"""The four components of the positive evaluation fibre of C^q_17.

The Weyl transform is handled by the group action in the manuscript.
Check the other three families over Q and test all 126 directions on
a sample of the x17=1 graph.
"""

from argparse import ArgumentParser
from hashlib import sha256
import json
import flint
from verify_fivefold_qstar_omega18 import B, P, Q, V, encode

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_p113_graph.json")


def families():
    ctx = flint.fmpq_mpoly_ctx.get(tuple("dcezbvth"))
    d, c, e, z, b, v, t, h = ctx.gens()
    base = [ctx.constant(0)] * 29
    base[0], base[3], base[9], base[24] = d, c, e, z
    base[22] = 6 * z - c * e
    first = base.copy()
    first[1], first[2], first[4] = 5 * b, -5 * v, -v
    first[11], first[12], first[15], first[16] = b, 2 * v, b, v
    second = base.copy()
    second[6], second[10], second[19], second[20] = h, -2 * h, t, 2 * t
    second[22] -= 9 * h * t
    second[25], second[26], second[27] = -3 * h * t, -c * h, c * t
    graph = first.copy()
    graph[1], graph[17], graph[19], graph[20] = -b, ctx.constant(1), t, 2 * t
    graph[3], graph[24] = e + 4 * b * t, -4 * v * t * t
    graph[22], graph[27] = 6 * graph[24] - graph[3] * e, graph[3] * t
    return dict(first=first, second=second, graph=graph)


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    E = model["E"]
    horizontal = []
    for pair, axis in [((0, 1), 2), ((1, 2), 0)]:
        m = tuple(int(i == axis) for i in range(6))
        row = [V.combine(r, E)[P.pairs.index(pair)].get(m, 0) for r in model["N1"]]
        horizontal.append(list(map(str, row)))
    assert horizontal == [[str(-int(i == j)) for i in range(22)] for j in (18, 7)]
    equations = [p for d in range(2, 6) for p in model["equations"][d]]
    assert len(equations) == 137
    records = {}
    for name, w in families().items():
        assert all(not f.compose(*w) for f in equations)
        rr = {
            i: f.compose(*w) + int(i == 125) - int(i == 103)
            for i, f in model["coefficients"].items()
        }
        rr = {i: f for i, f in rr.items() if f}
        tensor = V.combine(rr, E)
        assert not P.sparse_column(P.linearized(tensor, tensor))
        records[name] = dict(coordinates=list(map(str, w)), Euler=encode(rr))
        if name == "graph":
            at = (3, 0, 4, 0, 2, 5, 1, 0)
            point = {i: f(*at) for i, f in rr.items() if f(*at)}
            q = V.combine(point, E)
            _, jac = B.O.compact_rank([P.sparse_column(P.linearized(q, e)) for e in E])
            assert jac["rank"] == 109
            records[name].update(sample=at, sample_Euler=encode(point), full_Jacobi=jac)
    return dict(
        source=sha256(Q.CERTIFICATE.read_bytes()).hexdigest(),
        parameters=list("dcezbvth"),
        horizontal_rows=horizontal,
        equations=len(equations),
        families=records,
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: P113 graph, two affine six-spaces and full 126-direction rank.")
