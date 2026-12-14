#!/usr/bin/env python3
"""Divisorial Jacobian rank drop on the three x18 = 1 graphs."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from hashlib import sha256
import json

import flint
import numpy as np

from fivefold_vertical_jacobian import augmented
from verify_fivefold_qstar_five_section import S, matrix, mm, section, smith
from verify_fivefold_qstar_omega18 import pfaffian
from verify_fivefold_qstar_rank_one import Q, V, graph, restore

FILE = Q.CERTIFICATE.with_name("fivefold_qstar_u_divisors.json")
START = (2, 12, 9, 13, 6, 18)
TOP = (1, 2, 3, 4, 5, 6)
WEIGHTS = (4, 4, 3, 1, 2, 2)
CURVE = flint.fmpq_mpoly_ctx.get(("t",))


def polynomial(p):
    """A Q[t] polynomial with 31-integral coefficients, reduced modulo 31."""
    c = [0] * (int(p.total_degree()) + 1)
    for (j,), value in p.to_dict().items():
        c[int(j)] = S.residue(value)
    return flint.nmod_poly(c, 31)


def check(i, model, J):
    z = graph(i)
    a, b, c, d, e, f = [z[j] for j in (0, 9, 15, 17, 19, 20)]
    equations = (2 * a + b + f**2, e - f, c)
    assert not equations[i]
    t = CURVE.gen(0)
    line = [u + v * t**w for u, v, w in zip(START, TOP, WEIGHTS, strict=True)]
    product = CURVE.constant(1)
    for j, eq in enumerate(equations):
        if j != i:
            product *= eq.compose(*line)
    target = polynomial(product)
    assert target.degree() == (5, 7, 6)[i]

    coeff = restore(model, z)
    val = V.combine(coeff, model["E"])
    for ell in (3, 4):
        assert not pfaffian(val, 0, 1, 2, ell)
    leading = np.zeros(126, np.float32)
    polys = {}
    for j, p in coeff.items():
        weights = {
            sum(d * w for d, w in zip(m, WEIGHTS, strict=True)) for m in p.to_dict()
        }
        assert len(weights) == 1
        degree = weights.pop()
        leading[j] = S.residue(p(*TOP))
        u = polynomial(p.compose(*line))
        assert u.degree() <= degree and int(u[int(degree)]) == int(leading[j])
        polys[j] = u
    A = mm(J, leading)
    assert not mm(A, leading).any() and matrix(A).rank() == 110

    width = max(map(len, polys.values()))
    lift = np.zeros((126, width), np.float32)
    for j, u in polys.items():
        lift[j, :len(u)] = list(map(int, u))
    M = mm(J, lift)
    pivots = smith(M, limit=110)
    assert len(pivots) == 110 and all(len(d) == 1 for d in pivots[:-1])
    h = flint.nmod_poly(pivots[-1], 31)
    assert h and h.degree() == target.degree() and not h % target
    return dict(
        graph=i + 1,
        dependent_parameter=("a", "e", "c")[i],
        expected_product=str(product),
        expected_mod31=list(map(int, target)),
        rank_at_top=110,
        unit_pivots=[d[0] for d in pivots[:-1]],
        last_pivot=pivots[-1],
        degree=h.degree(),
    )


def compute():
    model = section.reconstruct()
    J = augmented(model)
    assert J.shape == (780, 126, 126)
    return dict(
        prime=31,
        polar_sha256=sha256(J.astype(np.uint8).tobytes()).hexdigest(),
        initial=START,
        top=TOP,
        weights=WEIGHTS,
        graphs=[check(i, model, J) for i in range(3)],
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
    print("PASS: vertical Jacobian divisors on B1, B2, B3")
