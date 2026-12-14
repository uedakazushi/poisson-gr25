#!/usr/bin/env python3
"""Two families on n=-4 with open H-orbits in the full Poisson scheme."""

from argparse import ArgumentParser
import json

import flint
from verify_fivefold_qstar_open_fourteen import matrix_from_lie

from verify_fivefold_omega8_model import (
    E,
    IDS,
    L,
    P,
    Q,
    V,
    lie,
    model,
    pfaffian,
    weights,
)

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_open.json")
# Positions among the x_i, y_i in the common model, in the order below.
SLOTS = dict(zip("a c d u v A B n t h s e f q z y".split(), IDS, strict=True))


def family_1(k, b, g, r):
    """Clear denominators by the Euler dilation of ratio r*D."""
    D = b**2 * g**2 - 24 * b * g - 32 * (b + g) - 48
    U = 32 * (k - 1) * (g + 2) ** 2
    W = 32 * (k - 1) * (b + 2) ** 2
    R = -4 * (k - 1) * (b * g**2 + 6 * b * g + 8 * b + 4 * g + 8)
    J = R + (U * b - W * g) / 8
    return r * D, dict(
        q=0,
        z=0,
        h=r * D,
        s=r**2 * D,
        n=-4 * r * D,
        t=-4 * r**2 * D,
        A=b * D,
        B=g * r**3 * D,
        u=U * r**3,
        v=W,
        e=J * r,
        f=R * r**2,
        c=r * (-8 * J - 3 * W * g / 2),
        d=r**2 * (-8 * R - 3 * U * b / 2),
        a=(
            -(b + g * r**3) * (D - 16 * (k - 1) * (b + 2) * (g + 2))
            + (k - 2) * (W - U * r**3)
        )
        / 2,
        y=-(U**2) * r**6 + (U * W + 3 * W * g * D + 24 * J * D + 9 * D**2) * r**3,
    )


def family_0(k, u, b, g):
    f = -u * b / 8
    e = k - 1 + b * f / 4
    return 0 * k + 1, dict(
        q=0,
        z=0,
        h=1,
        s=0,
        n=-4,
        t=0,
        A=b,
        B=g,
        u=u,
        v=0,
        e=e,
        f=f,
        c=-2 * e,
        d=4 * f,
        y=-(u**2),
        a=((3 - k) * u - k * b - g) / 2 + u * b**3 / 64,
    )


def ranks(columns):
    """Record an invertible minor using sparse elimination over Q."""
    span = L.Span()
    for j, col in enumerate(columns):
        span.add(col, j)
    rows = list(span.pivots)
    minor = flint.fmpq_mat(
        [[columns[j].get(row, 0) for j in span.selected] for row in rows]
    ).det()
    assert minor
    return dict(
        rank=len(span),
        cols=span.selected,
        det=str(minor),
        rows=[f"{i} " + " ".join(map(str, m)) for i, m in rows],
    )


def stabilizer(orbit, expected):
    span = L.Span()
    for i, col in enumerate(orbit):
        span.add(col, i)
    (generator,) = span.relations
    assert generator.get(15, 0) == 0
    # A trace-zero lift removes the scalar ambiguity of projective matrices.
    N = matrix_from_lie(generator)
    assert N.trace() == 0
    profile = [(N**i).rank() for i in range(1, 4)]
    assert profile == [expected, 1, 0]
    return dict(
        lie={str(j): str(v) for j, v in sorted(generator.items())},
        matrix=[list(map(str, row)) for row in N.tolist()],
        power_ranks=profile,
    )


def sample(coeff, ratio, at, expected):
    # Reverse the Euler dilation, so the sample is on h=1.
    scale = ratio(*at)
    assert scale
    values = [p(*at) / scale**j for p, j in zip(coeff, weights, strict=True)]
    T = V.combine({i: v for i, v in enumerate(values) if v}, E)
    assert not P.sparse_column(P.linearized(T, T))
    assert all(not pfaffian(T, 0, 1, 2, j) for j in (3, 4))
    orbit = [P.sparse_column(P.lie_derivative(v, T)) for v in lie]
    assert len(orbit) == 15
    orbit.append(P.sparse_column(T))
    evaluated = [{k: p for k, p in col.items() if not any(k[1])} for col in orbit]
    checks = dict(
        G=ranks(orbit[:-1]),
        H=ranks(orbit),
        evaluation=ranks(evaluated),
        jacobi=ranks([P.sparse_column(P.linearized(T, b)) for b in E]),
    )
    assert [m["rank"] for m in checks.values()] == [14, 15, 8, 111]
    return dict(
        parameters=at,
        euler_ratio=str(scale),
        euler_coefficients=list(map(str, values)),
        **checks,
        stabilizer=stabilizer(orbit, expected),
    )


def verify(co, den, family, names, at, expected):
    ring = flint.fmpq_mpoly_ctx.get(tuple(names))
    k, *args = ring.gens()
    ratio, params = family(k, *args)
    assert params.keys() == SLOTS.keys()
    zero = ring.constant(0)
    row = [zero] * 29
    row[28] = k
    for label, index in SLOTS.items():
        row[index] = zero + params[label]
    divisor = den.compose(*row)
    assert divisor and divisor(*at)
    scaled = [p.compose(*row) for p in co]
    assert all(not p % divisor for p in scaled)
    coeff = [p // divisor for p in scaled]
    assert {i: p for i, p in enumerate(coeff) if weights[i] == 0 and p} == {
        125: 1,
        103: -k,
        122: 1,
        109: 1,
    }
    tensor = V.combine({i: p for i, p in enumerate(coeff) if p}, E)
    assert all(not pfaffian(tensor, 0, 1, 2, j) for j in (3, 4))
    assert not P.sparse_column(P.linearized(tensor, tensor))
    return dict(
        variables=names,
        scaled_coordinates={j: str(row[i]) for j, i in SLOTS.items()},
        scaled_euler_sha256=Q.digest_polynomials(coeff),
        scaled_euler_terms=sum(map(len, coeff)),
        sample=sample(coeff, ratio, at, expected),
    )


def compute():
    _, co, den = model()
    assert len(co) == len(E) == 126
    return {
        "M1": verify(co, den, family_1, ["k", "b", "g", "r"], [2, 1, 2, 1], 3),
        "M0": verify(co, den, family_0, ["k", "u", "b", "g"], [2, 1, 2, 1], 2),
    }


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
    print("PASS: M1 and M0 have smooth open H-orbits of dimension 15 over Omega_8")
