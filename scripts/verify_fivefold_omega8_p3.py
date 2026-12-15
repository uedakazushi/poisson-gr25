#!/usr/bin/env python3
"""A Poisson pencil over a moving point of the Omega_8 surface P3."""

from argparse import ArgumentParser
import json

import flint

from verify_fivefold_omega8_model import IDS, model, pfaffian
from verify_fivefold_omega8_open import ranks
from verify_fivefold_omega8_samples import E, F, L, P, Q, V, lie, sample

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_p3.json")
R = flint.fmpq_mpoly_ctx.get(("r",))
(r,) = R.gens()
ZERO = R.constant(0)


def curve():
    """Use the unscaled slice q=1, kappa=t=2 and H=r."""
    row = [ZERO] * 29
    values = [
        (65 * r + 16) / 2,
        0,
        0,
        0,
        0,
        -64 * r - 8,
        -8 - r,
        8,
        2,
        8 * r,
        2 * r,
        F(-4, 9),
        F(-8, 9),
        1,
        16,
        16 * (r * r + 2 * r + 2),
        2,
    ]
    for j, v in zip([*IDS, 28], values, strict=True):
        row[j] = ZERO + v
    eq, co, den = model()
    d = den.compose(*row)
    assert d and d.is_constant()
    assert not any(p.compose(*row) for p in eq)
    coeff = [p.compose(*row) / d.leading_coefficient() for p in co]
    assert max(p.total_degree() for p in coeff if p) == 4
    return coeff


def field(row):
    out = [{} for _ in range(P.N)]
    for t, vector in zip(row, lie, strict=True):
        if t:
            for j, part in enumerate(vector):
                L.accumulate(out[j], part, t)
    return out


def stabilizers(pi):
    # Seek vector fields sum r^a y_{ai} L_i preserving the whole curve.
    cols = [P.sparse_column(P.lie_derivative(v, pi)) for v in lie]
    span = L.Span()
    for a in range(4):
        for i, col in enumerate(cols):
            span.add(
                {
                    (key, m + a): b
                    for key, p in col.items()
                    for (m,), b in p.to_dict().items()
                },
                (a, i),
            )
    assert len(span) == 54
    X = [ZERO] * 15
    X[8:12] = [-8 * r, -4 * r, ZERO + 1, ZERO + 2]
    rel = next(v for v in span.relations if any(j == 14 for _, j in v))
    Y = [ZERO] * 15
    for (a, i), t in rel.items():
        Y[i] += t * r**a
    assert Y[14] == (2 * r - 1) * (2 * r + 3) / 90
    return X, Y


def compute():
    co = curve()
    pi = V.combine({i: p for i, p in enumerate(co) if p}, E)
    X, Y = stabilizers(pi)
    x, y = field(X), field(Y)
    assert not P.sparse_column(P.lie_derivative(x, pi))
    assert not P.sparse_column(P.lie_derivative(y, pi))
    beta = P.wedge(x, y)
    for a, b in [(pi, pi), (pi, beta), (beta, beta)]:
        assert not P.sparse_column(P.linearized(a, b))

    # At r=2 the derivative of the original curve and that of the
    # pencil are independent modulo the H-orbit.
    point = sample("P3", H=2, k=2, t=2)
    assert point == V.combine({i: p(2) for i, p in enumerate(co) if p(2)}, E)
    derivative = V.combine(
        {i: p.derivative(0)(2) for i, p in enumerate(co) if p.derivative(0)(2)}, E
    )
    orbit = [P.sparse_column(P.lie_derivative(v, point)) for v in lie]
    orbit.append(P.sparse_column(point))
    directions = [
        P.sparse_column(derivative),
        {key: p(2) for key, p in P.sparse_column(beta).items()},
    ]
    minors = [ranks(orbit + directions[:j]) for j in range(3)]
    assert [m["rank"] for m in minors] == [13, 14, 15]
    moved = [
        P.add(row, {m: p(2) for m, p in part.items() if p(2)})
        for row, part in zip(point, beta, strict=True)
    ]
    values = [pfaffian(moved, 0, 1, 2, j).get((0,) * P.N, 0) for j in (3, 4)]
    assert values == [F(5, 72), F(5, 36)]
    return dict(
        kappa=2,
        t=2,
        q=1,
        H="r",
        at=2,
        curve_euler_sha256=Q.digest_polynomials(co),
        curve_degree=4,
        stabilizer_system_rank=54,
        X=list(map(str, X)),
        Y=list(map(str, Y)),
        zero_brackets=["[pi,pi]", "[pi,beta]", "[beta,beta]"],
        pfaffians_at_r2_pencil1_origin=list(map(str, values)),
        minors=minors,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print("PASS: P3 has a moving Poisson pencil with saturated differential rank 15")
