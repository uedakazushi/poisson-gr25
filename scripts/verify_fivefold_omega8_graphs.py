#!/usr/bin/env python3
"""Two rational charts over the generic Omega_8 point, with full Jacobi tests."""

from argparse import ArgumentParser
import json

import flint

from verify_fivefold_omega8_model import (
    model,
    Q,
    P,
    V,
    L,
    E,
    weights,
    lie,
    pfaffian,
    IDS,
)

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_graphs.json")
NAMES = "a c d u v A B n t h s e f q z y".split()


def chart(index, ring):
    """Cover h*s != 0 using polynomial parameters for both graphs."""
    k, r, V0, p, m, *extra = ring.gens()
    if index == 1:
        (ell,) = extra
        h, A, v = ell * r, -2 * ell, ell * V0
        e, f = (k - 1) * p * h, (k - 1) * m * h * r
        N = -2 * (p + m)
    else:
        assert index == 2
        A, a = extra
        h, v, e, f = -A * r / 2, V0, p, m
        N = ring.constant(2)
    s = h * r
    U = r**2 * v + N * (r * e - f)
    u = r * U
    if index == 1:
        a = (
            ell * (2 * (k - 1) * p + 1)
            + r * (2 * f + s)
            - (u + v + (k - 2) * (u - v)) / 2
        )
        assert (k - 1) * N * h * s == -2 * (e * s + f * h)
        assert r * (2 * a + (k - 2) * (u - v) + u + v) == 2 * (
            2 * e + h
        ) + 2 * r**2 * (2 * f + s)
    y = (
        -(u**2)
        + u * v
        + 2 * v * h * r**2 * (N + 1)
        + s * (N + 1) * (2 * N * e + (N + 1) * h)
    )
    params = dict(
        a=a,
        c=2 * N * e + 3 * r * v,
        d=2 * N * f + 3 * U,
        u=u,
        v=v,
        A=A,
        B=A * r**3,
        n=N * h,
        t=N * s,
        h=h,
        s=s,
        e=e,
        f=f,
        q=ring.constant(0),
        z=ring.constant(0),
        y=y,
    )
    assert list(params) == NAMES and A * r == -2 * h
    assert u + v - N * (r**2 * e - r * f) == (1 + r**3) * v
    return params


def minor(columns):
    """Use the pivot rows of an exact column reduction for a minor witness."""
    span = L.Span()
    for j, col in enumerate(columns):
        span.add(col, j)
    rows = list(span.pivots)
    det = flint.fmpq_mat(
        [[columns[j].get(row, 0) for j in span.selected] for row in rows]
    ).det()
    assert det
    return dict(
        rank=len(span),
        columns=span.selected,
        rows=[[i, *m] for i, m in rows],
        det=str(det),
    )


def sample(coeff, at):
    def evaluate(polys):
        return V.combine({i: p(*at) for i, p in enumerate(polys) if p}, E)

    tensor = evaluate(coeff)
    col = P.sparse_column
    orbit = [col(P.lie_derivative(w, tensor)) for w in lie]
    assert len(orbit) == 15
    H = orbit + [col(tensor)]
    velocities = [col(evaluate(p.derivative(j) for p in coeff)) for j in range(len(at))]
    family = H + velocities
    ev = [{key: c for key, c in row.items() if not any(key[1])} for row in family]
    return dict(
        parameters=at,
        G_rank=L.rank(orbit),
        H_rank=L.rank(H),
        positive_rank=L.rank(velocities[1:]),
        evaluation_rank=L.rank(ev),
        H_plus_family=minor(family),
        jacobi=minor([col(P.linearized(tensor, b)) for b in E]),
    )


def verify(index, eq, co, den):
    names = ["k", "r", "V", "p", "m"] + (["l"] if index == 1 else ["A", "a"])
    at = [2, 2, 3, 1, 2] + ([1] if index == 1 else [1, 1])
    ring = flint.fmpq_mpoly_ctx.get(tuple(names))
    params = chart(index, ring)
    row = [ring.constant(0)] * 29
    k = ring.gen(0)
    row[28] = k
    for name, j in zip(NAMES, IDS, strict=True):
        row[j] = params[name]
    assert not any(p.compose(*row) for p in eq)
    divisor = den.compose(*row)
    assert divisor and divisor(*at)
    nums = [p.compose(*row) for p in co]
    assert all(not p % divisor for p in nums)
    coeff = [p // divisor for p in nums]
    assert {i: p for i, p in enumerate(coeff) if p and weights[i] == 0} == {
        125: 1,
        122: 1,
        109: 1,
        103: -k,
    }
    tensor = V.combine({i: p for i, p in enumerate(coeff) if p}, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    assert all(not pfaffian(tensor, 0, 1, 2, j) for j in (3, 4))
    ranks = sample(coeff, at)
    assert ranks["G_rank"] == 12 + index and ranks["H_rank"] == 13 + index
    assert ranks["positive_rank"] == 4 + index and ranks["evaluation_rank"] == 8
    assert ranks["H_plus_family"]["rank"] == 15 + index
    assert ranks["jacobi"]["rank"] == 111 - index
    return dict(
        variables=names,
        coordinates={name: str(p) for name, p in params.items()},
        Euler_terms=sum(map(len, coeff)),
        Euler_sha256=Q.digest_polynomials(coeff),
        jacobi_zero=True,
        both_pfaffians_zero=True,
        sample=ranks,
    )


def compute():
    eq, co, den = model()
    assert len(eq) == 168 and len(co) == 126
    return {f"R{i}": verify(i, eq, co, den) for i in (1, 2)}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print(
        "PASS: Omega8 rational charts of dimensions 5 and 6, components of dimensions 16 and 17"
    )
