#!/usr/bin/env python3
"""Three polynomial families across the two branches of Omega_7 at q_star."""

from argparse import ArgumentParser
import json

import flint
from verify_fivefold_qstar_rank_one import Q, P, V, restore

FILE = Q.CERTIFICATE.with_name("fivefold_omega7_family.json")
CTX = flint.fmpq_mpoly_ctx.get(("z", "a", "d", "e", "r", "l", "q", "s", "t"))
z, a, d, e, r, ell, q, s, t = CTX.gens()
p = 2 * a + d
ZERO = CTX.constant(0)
COORDS = [29, 88, 101, 102, 113, 115, 116, 118]


def family(model):
    X = [ZERO] * 29
    X[0], X[3], X[9] = a, d, d
    X[1] = X[11] = X[15] = e
    X[2] = X[4] = -r
    X[12], X[16], X[17], X[18], X[19], X[20] = 2 * r, r, ell, q, s, t
    X[22], X[27] = -d * d, -(4 * a + d) * s + p * t - 4 * r * ell
    # Reduction by the common relation does not change the three graphs.
    rel = r * q - e * t
    f = {j: w % rel for j, w in restore(model, X).items()}
    correction = {
        122: 1,
        50: -d,
        46: -d * d,
        48: -4 * r,
        37: 8 * d * r * (s - t),
        111: 8 * r * (s - t),
    }
    for j, w in correction.items():
        f[j] = f.get(j, ZERO) + z * w
    assert [f[j] for j in COORDS] == list(CTX.gens()[1:])
    assert {j: w for j, w in f.items() if w and model["weights"][j] == 0} == {
        125: 1,
        103: -1,
        122: z,
    }
    return X, f


def compute():
    source, model = Q.reconstruct()
    data = json.loads(Q.CERTIFICATE.read_text())
    assert all(data[k] == v for k, v in source.items())
    model["weights"] = Q.local_basis()[1]
    X, f = family(model)
    # At q=1 every variable other than z has weight one before normalization.
    one = CTX.constant(1)
    tables = [
        [z, -(d + 4 * z * e * t * t + t * t) / 2, d, e, e * t, ell, one, s, t],
        [z, a, d, e, e * t, ell, one, t, t],
        [z, a, d, ZERO, ZERO, ell, one, s, t],
    ]
    checks = []
    for i, row in enumerate(tables):
        rels = [r * q - e * t] + [
            [p * q + (4 * z * r + t) * t, p * e + (4 * z * r + t) * r],
            [s - t],
            [e, r],
        ][i]
        assert all(not w.compose(*row) for w in rels)
        coeff = {j: w.compose(*row) for j, w in f.items() if w}
        val = V.combine(coeff, model["E"])
        assert not P.sparse_column(P.linearized(val, val))
        checks.append(
            dict(
                graph=list(map(str, row)), nonzero=sum(bool(w) for w in coeff.values())
            )
        )
    assert p * (q + 4 * z * e) + (t + 4 * z * r) ** 2 == p * q + (
        t + 4 * z * r
    ) * t + 4 * z * (p * e + (4 * z * r + t) * r)
    assert r * (q + 4 * z * e) - e * (t + 4 * z * r) == r * q - e * t
    # Check orbit independence at the vertex of the common graph.
    basis = model["E"]
    base = V.combine({125: 1, 103: -1}, basis)
    lie = Q.C.C.chart_model()[3]
    orbit = [P.sparse_column(P.lie_derivative(u, base)) for u in lie]
    assert Q.L.rank(orbit) == 9
    ranks = []
    for i in range(9):
        col = {j: w.derivative(i)(*([0] * 9)) for j, w in f.items()}
        orbit.append(P.sparse_column(V.combine(col, basis)))
        ranks.append(Q.L.rank(orbit))
    assert ranks == list(range(10, 19))
    return dict(
        variables=list(map(str, CTX.gens())),
        at_star=list(map(str, X)),
        coefficients={str(j): str(w) for j, w in sorted(f.items()) if w},
        coordinates=COORDS,
        graphs=checks,
        orbit_ranks=ranks,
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
        assert data == json.loads(FILE.read_text())
    print("PASS: three relative Omega7 families and independent orbit directions")
