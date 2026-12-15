#!/usr/bin/env python3
"""Full equivariant slice and low order obstructions at B(-32/3)."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
import json
import sympy as S
from flint import fmpq_mpoly_ctx
from verify_fivefold_nonvertical_e5 import (
    E, F, P, Q, V, at, bracket, col, curve, orbit, pfaffian, rank
)
from verify_fivefold_omega8_model import L
from verify_fivefold_torus_exhaustion import W

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_b_special.json")
ROOT = S.Rational(-32, 3)
NAMES = tuple("usbcdefghij")
K = fmpq_mpoly_ctx.get(NAMES)


def span(cols):
    result = L.Span()
    for i, w in enumerate(cols):
        result.add(w, i)
    return result


def serialize(row):
    return {str(i): str(v) for i, v in sorted(row.items()) if v}


def normal_basis():
    B, R = curve()
    q = at(B, ROOT)
    D = span([bracket(q, v) for v in E])
    H = orbit(q) + [col(q)]
    n = [at(B, ROOT, True), at(R, ROOT)]
    basis = span(H + list(map(col, n)))
    for rel in D.relations:
        z = V.combine(rel, E)
        if basis.add(col(z), len(n)+16)[0]:
            n.append(z)
    assert len(n) == 11 and len(basis) == 23
    return q, n, D


def mul(b, v):
    return [{i: b*a for i, a in w.items()} for w in v]


def obstructions(n, D):
    u, s, b, c, d, e, f, g, h, i, j = K.gens()
    v = [{} for _ in n[0]]
    for b0, z in zip(K.gens(), n, strict=True):
        v = [P.add(a1, a2) for a1, a2 in zip(v, mul(b0, z), strict=True)]
    W = [None, v]
    obs = defaultdict(lambda: K.constant(0))
    for k in (2, 3):
        equations = defaultdict(dict)
        for key, p in bracket(v, W[-1]).items():
            for m, val in p.to_dict().items():
                equations[tuple(map(int, m))][key] = val * (F(-1, 2) if k == 2 else -1)
        correction = defaultdict(lambda: K.constant(0))
        for m, eq in equations.items():
            r, row = D.solve(eq)
            t = K.from_dict({m: F(1)})
            for slot, val in r.items():
                obs[slot] += t*val
            for slot, val in row.items():
                correction[slot] += t*val
        W.append(V.combine(correction, E))
    quads = [
        100*b*e-50*b*f+200*b*g+225*b*u+25*d**2-1260*e*h-210*e*i
        +1470*f*h+420*f*i-420*g*h-945*h*u+441*j**2,
        c*(2*e+2*g+3*u), 50*d*g+75*d*u+42*f*j+42*g*j,
        e*(-2*g+3*u), -3*e**2-10*e*g+4*f*g+3*f*u-2*g**2,
        3*e**2+10*e*g-2*f*g+4*g**2+3*g*u,
        -20*e*h+10*g*i+45*i*u+42*j**2,
        j*(-2*e-2*g+3*u), 10*b*j-15*d*i-42*h*j-21*i*j,
        5*d*e-21*e*j+42*f*j+14*g*j, (25*d+63*j)*(f+g),
        d*j-f*i-g*i, e*(f+g), (f-g)*(f+g),
    ]
    def coeff(p, degree=3):
        return {tuple(map(int, m)): a for m, a in p.to_dict().items() if sum(m) <= degree}
    qspace = span([coeff(z) for z in quads])
    projected = span([coeff(w, 2) for w in obs.values()])
    assert len(qspace) == len(projected) == 14
    assert all(not projected.solve(coeff(z))[0] for z in quads)
    polys = list(obs.values()) + [x*z for x in K.gens() for z in quads]
    powers = span([coeff(p) for p in polys])
    cubic = c**2*e
    residual, proof = powers.solve(coeff(cubic))
    assert not residual
    return dict(quadratics=list(map(str, quads)), cubic=str(cubic),
                cubic_combination=serialize(proof), jet_dimension=len(powers))


def compute():
    q, n, D = normal_basis()
    coords = span(list(map(col, E)))
    qc = coords.solve(col(q))[1]
    normals = [coords.solve(col(w))[1] for w in n]
    ids = [i for i, (a, b, c) in enumerate(W) if a == b+c]
    assert all(set(w) <= set(ids) for w in [qc]+normals)
    assert len(ids) == 45
    cuts = [101, 95, 119, 91]
    free = [i for i in ids if i not in cuts]
    T = orbit(q) + [col(q)]
    assert all(not set(cuts).intersection(w) for w in normals)
    assert not set(cuts).intersection(D.selected)
    assert len(span(T + [col(E[i]) for i in free])) == 53
    assert len(span([bracket(q, E[i]) for i in free])) == 30
    ring = fmpq_mpoly_ctx.get(tuple("x"+str(i) for i in free))
    a = V.combine(dict(zip(free, ring.gens())) |
                  {i: ring.constant(qc.get(i, 0)) for i in cuts}, E)
    raw = bracket(a, a)
    independent = span([p.to_dict() for p in raw.values()])
    assert len(independent) == 139
    negative = [E[i] for i in (48, 105, 123)]
    assert all(not bracket(x, y) for x, y in combinations_with_replacement([q]+negative, 2))
    w = P.badd(q, V.combine({48: 1, 105: 2, 123: 3}, E))
    assert any(pfaffian(w, *I) for I in combinations(range(5), 4))
    return dict(point=serialize(qc), fixed=ids, cuts=cuts,
                coefficient_rank=len(independent), normals=list(map(serialize, normals)),
                orbit=rank(T, 12), jacobi=rank([bracket(q, z) for z in E], 103),
                negative=rank(T + list(map(col, negative)), 15),
                obstructions=obstructions(n, D))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: B(-32/3), full slice, dimensions and obstructions")
