#!/usr/bin/env python3
"""The fifth six-dimensional component through P115 and its saturation."""

from argparse import ArgumentParser
import json
import flint
from verify_fivefold_qstar_rank_one import Q, P, V, restore, rank
from verify_fivefold_qstar_pencils import evaluate

FILE = Q.CERTIFICATE.with_name("fivefold_qstar_fifth.json")
CTX = flint.fmpq_mpoly_ctx.get(tuple("abcdekpust"))
AT = (0, 0, 0, 0, 0, 1, 2, 3, 4, 5)


def graph():
    k, p, u, s, t = CTX.gens()[5:]
    z = [CTX.constant(0)] * 29
    z[0] = -k
    z[3] = z[9] = k
    z[11] = z[15] = z[21] = p
    z[17], z[18], z[19], z[20] = u, CTX.constant(1), s, t
    z[22], z[27], z[28] = -k * k, k * (3 * s - t), -k * p
    return z


def constants(tensor):
    def pair(i, j):
        row = P.entry(tensor, i, j)
        assert all(m[5] == 0 for m in row)
        return sum(
            v * CTX.from_dict({tuple(m[:5]) + (0,) * 5: 1}) for m, v in row.items()
        )

    A, B, D, E, C, F, G, H, I, J = [
        pair(i, j) for i in range(5) for j in range(i + 1, 5)
    ]
    det = (
        A * (-(H + G) * G + I * (E + F))
        + F * (B * G - C * (E + F))
        + D * (-B * I + C * (H + G))
    )
    p, q, r = C * J - F * I + G * H, -B * J + D * I - E * H, A * J - D * G + E * F
    s, w = -A * I + B * G - C * E, A * H - B * F + C * D
    assert not det and not p * w * w - q * s * w + r * s * s
    point = (0, 0, 1, 0, 0) + AT[5:]
    delta = (B * B - 4 * A * C)(*point)
    deriv = (C * w * w + B * s * w + A * s * s)(*point)
    assert delta == 288 and deriv == 1088
    return dict(
        point=point,
        delta=str(delta),
        psi_j=str(deriv),
        values=[str(h(*point)) for h in (A, B, C, D, E, F, G, H, I, J)],
    )


def compute():
    source, model = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    z = graph()
    equations = [p for w in range(2, 6) for p in model["equations"][w]]
    assert len(equations) == 137 and all(not p.compose(*z) for p in equations)
    E = model["E"]
    coeff = restore(model, z)
    tensor = V.combine(coeff, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    image = constants(tensor)
    _, _, _, lie = Q.C.C.chart_model()
    k = CTX.gens()[5]
    vf = [P.add(P.add(a, b, -k), c, -k * k) for a, b, c in zip(lie[3], lie[0], lie[5])]
    assert not P.sparse_column(P.lie_derivative(vf, tensor))
    val = V.combine({j: p(*AT) for j, p in coeff.items()}, E)
    jac = [P.sparse_column(P.linearized(val, v)) for v in E]
    _, full = rank(jac, 109)
    action = [P.lie_derivative(u, val) for u in lie] + [val]
    orbit = [P.sparse_column(u) for u in action]
    _, ev = rank([evaluate(u, [0] * 6) for u in action], 8)
    _, h = rank(orbit, 15)
    for i in [5, 6]:
        velocity = {j: p.derivative(i)(*AT) for j, p in coeff.items()}
        orbit.append(P.sparse_column(V.combine(velocity, E)))
    _, sat = rank(orbit, 17)
    return dict(
        graph=list(map(str, z)),
        sample=AT[5:],
        euler={i: str(p) for i, p in coeff.items()},
        jacobi=full,
        evaluation=ev,
        H=h,
        H_and_two_parameters=sat,
        constants=image,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(FILE.read_text()) == data
    print("PASS: fifth branch, 17-dimensional saturation and constant image")
