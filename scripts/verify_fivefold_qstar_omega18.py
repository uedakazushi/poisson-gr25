#!/usr/bin/env python3
"""A seven-dimensional branch of the positive fibre giving a second 18-component."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import verify_fivefold_qstar_positive as Q
from verify_fivefold_s_zero_component import B, P, V, F, encode
from verify_fivefold_qstar_pencils import pfaffian
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates" / "fivefold_qstar_omega18.json"
)
INDICES = (0, 1, 2, 3, 9, 15, 16)
AT = (1, 2, 3, 4, 5, 6, 7)


def compute():
    source, m = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    E, _, _, lie = Q.C.C.chart_model()
    ctx = flint.fmpq_mpoly_ctx.get(tuple("x" + str(i) for i in INDICES))
    z = [ctx.constant(0) for _ in range(29)]
    for i, v in zip(INDICES, ctx.gens(), strict=True):
        z[i] = v
    z[11] = z[15]
    z[4] = -z[16]
    z[12] = 2 * z[16]
    z[22] = -z[3] * z[9]
    assert all(not f.compose(*z) for d in range(2, 6) for f in m["equations"][d])
    rr = {
        i: f.compose(*z) + int(i == 125) - int(i == 103)
        for i, f in m["coefficients"].items()
    }
    rr = {i: f for i, f in rr.items() if f}
    tensor = V.combine(rr, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    assert not pfaffian(tensor, 0, 1, 2, 3) and not pfaffian(tensor, 0, 1, 2, 4)
    assert any(pfaffian(tensor, i, j, 3, 4) for i, j in [(0, 1), (0, 2), (1, 2)])
    fixed = {}
    for j, c in [(8, -z[9] * z[16]), (10, z[15]), (11, z[16])]:
        for k, v in P.sparse_column(P.lie_derivative(lie[j], tensor)).items():
            fixed[k] = fixed.get(k, 0) + c * v
    assert not any(fixed.values())
    for j, i in [(8, 0), (10, 3), (11, 4)]:
        assert matrix_from_lie({j: 1}).todok() == {(2, i): 1}

    def evaluate(f):
        return f(*AT)

    point = {i: evaluate(f) for i, f in rr.items() if evaluate(f)}
    velocity = [
        {
            i: evaluate(f.derivative(j))
            for i, f in rr.items()
            if evaluate(f.derivative(j))
        }
        for j in range(7)
    ]
    q, _, _, _, _, linear = B.linear_data(point, E, lie)
    assert linear["T_G_H_dimensions"] == [18, 14, 15]
    assert (
        linear["H_Lie_kernel"]
        == linear["G_Lie_kernel"]
        == [[[8, "-5"], [10, "6/7"], [11, "1"]]]
    )
    columns = [P.sparse_column(P.lie_derivative(f, q)) for f in lie]
    columns += [P.sparse_column(q)]
    columns += [P.sparse_column(V.combine(v, E)) for v in velocity]
    _, combined = B.O.compact_rank(columns)
    assert combined["rank"] == 18

    def constant(column):
        return {k: v for (k, b), v in column.items() if not any(b[:5])}

    _, ev = B.O.compact_rank([constant(c) for c in columns])
    assert ev["rank"] == 8
    assert constant(P.sparse_column(q)) == constant(
        P.sparse_column(V.combine({125: F(1), 103: F(-1)}, E))
    )
    return dict(
        source=sha256(Q.CERTIFICATE.read_bytes()).hexdigest(),
        indices=INDICES,
        coordinates=list(map(str, z)),
        Euler=encode(rr),
        all_Jacobi_zero=True,
        both_horizontal_Pfaffians_zero=True,
        sample=AT,
        sample_Euler=encode(point),
        velocities=list(map(encode, velocity)),
        linear=linear,
        H_plus_family=combined,
        origin_evaluation=ev,
        connected_stabilizer_generator="(-x9*x16)E20+x15 E23+x16 E24",
    )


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
    print(
        "PASS: a positive seven-space with full H-saturation of dimension 18 and evaluation Omega8."
    )
