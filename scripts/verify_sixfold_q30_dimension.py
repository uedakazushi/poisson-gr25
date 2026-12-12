#!/usr/bin/env python3
"""Exact parameter cut at q30 and separation from the r-type components.

The cut is made AFTER the orbit directions have been split off. The 222
image equations, the whole Jacobi target and x5,x6,x7 are retained.
Reduction modulo m times the previous ideal avoids storing a complete jet.
The calculation of the lifted Yang--Baxter cone uses the Lie bracket in
sl5, separately from the intrinsic Jacobi test.
"""
from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from itertools import chain, combinations, combinations_with_replacement
from math import comb
from pathlib import Path
import json

from flint import fmpq, fmpq_mat
import polyvectors as P
import verify_bd_components as BD
from verify_borel_reduction import reflection
import verify_sixfold_q30_completion as C

CERTIFICATE = Path(__file__).resolve().parents[1]/'certificates'/'sixfold_q30_dimension.json'
DIRECTION = (1, 2, 3, 4, 5)
accumulate = C.L.accumulate


def order(m):
    return len(m), m


def rref(rows):
    """Reduced rows of sparsely represented polynomials, lowest degree first."""
    pivots = {}
    for source in rows:
        row = source.copy()
        while row:
            m = min(row, key=order)
            if m in pivots:
                accumulate(row, pivots[m], -row[m])
            else:
                pivots[m] = {u:c/row[m] for u,c in row.items()}
                break
    for m in sorted(pivots, key=order, reverse=True):
        for n,row in pivots.items():
            if n != m and m in row:
                accumulate(row, pivots[m], -row[m])
    for m,row in pivots.items():
        assert row[m] == 1 and row.keys() & pivots.keys() == {m}
    return pivots


def remainder(m, pivots):
    if m not in pivots:
        return {m:fmpq(1)}
    return {u:-c for u,c in pivots[m].items() if u != m}


def digest(pivots):
    rows = [C.Q.encode_parameter_polynomial(pivots[m]) for m in sorted(pivots, key=order)]
    return sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest()


def cut():
    base,basis,projector,normals,_ = C.setup()
    q = P.badd(C.L.source_point(), C.L.J.from_B(C.Q.ADDITIONS))
    assert base.column() == P.sparse_column(q)
    pfaffians = [C.L.numeric_rank_witness(b) for b in (q, reflection(q))]
    assert [w['pfaffian'] for w in pfaffians] == [2122974000, -2231950000]
    assert all(w['point'] == [1,2,3,5,7,11] for w in pfaffians)
    assert all(any(P.badd(q, reflection(q), sign)) for sign in (1,-1))

    return {'pfaffians':pfaffians,
            'parameter_fiber':fiber(basis, projector, normals, False),
            'first_order_fiber':fiber(basis, projector, normals, True)}


def fiber(basis, projector, normals, thick):
    # Variables ordered t, x5, x6, x7 and optionally s=u3 with s^2=0.
    directions = [C.combine(normals, dict(enumerate(DIRECTION)))] + normals[5:]
    if thick:
        directions.append(normals[3])
    count = len(directions)
    terms = {(i,):v for i,v in enumerate(directions)}
    words = [()] + list(terms)
    pivots = {}
    pairs = {}
    records = []
    hilbert = [1,count]
    for degree in range(2,8):
        words.extend(combinations_with_replacement(range(count), degree))
        multiples = ({tuple(sorted(m+(i,))):c for m,c in row.items()}
                     for row in pivots.values() for i in range(count))
        fixed = [{(4,4):fmpq(1)}] if thick else []
        product = rref(chain(multiples, fixed))
        # Work in S/(m J_{d-1}+m^{d+1}). Old image corrections are
        # representatives modulo J_{d-1}, hence suffice in all products.
        rhs = {}
        for m,n in combinations_with_replacement(terms, 2):
            if len(m)+len(n) > degree:
                continue
            reduced = remainder(tuple(sorted(m+n)), product)
            if not reduced:
                continue
            if (m,n) not in pairs:
                pairs[m,n] = terms[m].bracket(terms[n])
            for u,c in reduced.items():
                accumulate(rhs.setdefault(u, {}), pairs[m,n], c/2 if m == n else c)

        equations,corrections = {},{}
        for m,column in rhs.items():
            residual,lift = projector.solve(column)
            for key,c in residual.items():
                equations.setdefault(key, {})[m] = c
            if lift:
                corrections[m] = {i:-c for i,c in lift.items()}
        pivots = rref(chain(product.values(), equations.values()))
        # Check compatibility of consecutive quotients, allowing cached
        # brackets only for coefficients already verified to be unchanged.
        lifts = {}
        for m,row in corrections.items():
            for u,c in remainder(m, pivots).items():
                accumulate(lifts.setdefault(u, {}), row, c)
        for m in words:
            if len(m) < 2:
                continue
            v = lifts.get(m, {})
            if len(m) < degree:
                assert C.combine(basis, v).column() == (terms[m].column() if m in terms else {})
            elif v:
                terms[m] = C.combine(basis, v)
        free = [m for m in words if m not in pivots]
        hilbert.append(sum(len(m) == degree for m in free))
        assert len(words) == comb(count+degree, count)
        assert len(free) == sum(hilbert)
        records.append({'degree':degree, 'rank_before_residuals':len(product),
                        'truncated_ideal_rank':len(pivots),
                        'rref_sha256':digest(pivots)})
        print('q30 parameter cut', count, degree, len(product), len(pivots), len(free), flush=True)
    assert hilbert == ([1,5,12,12,8,6,2,0] if thick else [1,4,8,5,3,2,1,0])
    assert all(pivots[m] == {m:1} for m in words if len(m) == 7)
    return {'direction':list(DIRECTION), 'square_zero_u3':thick, 'stages':records,
            'hilbert':hilbert, 'length':len(free), 'standard_monomials':list(map(list, free)),
            'normal_dimension':4, 'full_local_dimension':26,
            'lower_bound_dependency':'prop:ga3-seventh-degeneration'}


def matrix(i):
    a,b = P.labels[i]
    return {(a,b):1} if a != b else {(a,a):1, (4,4):-1}


@cache
def lie(i,j):
    # Coordinates use H_i=E_ii-E_44, hence omit the last diagonal entry.
    raw = C.L.J.matrix_bracket(matrix(i), matrix(j))
    return {P.labels.index(m):c for m,c in raw.items() if m != (4,4)}


@cache
def structure(k,l):
    a,b = P.gpairs[k]
    c,d = P.gpairs[l]
    result = {}
    for i,j,r,s,sign in ((a,c,b,d,1),(a,d,b,c,-1),(b,c,a,d,-1),(b,d,a,c,1)):
        for h,e in lie(i,j).items():
            if h in (r,s) or r == s:
                continue
            key = tuple(sorted((h,r,s)))
            parity = (h>r)+(h>s)+(r>s)
            result[key] = result.get(key, 0)+(-1)**parity*sign*e
    return {k:c for k,c in result.items() if c}


def schouten(r,s):
    result = {}
    for k,c in r.items():
        for l,e in s.items():
            accumulate(result, structure(k,l), c*e)
    return result


def add_wedge(row,i,j,c):
    assert i != j
    if i > j:
        i,j,c = j,i,-c
    k = P.gpairs.index((i,j))
    row[k] = row.get(k,0)+c


def lifted_cone():
    standard = {}
    for i,j in combinations(range(5), 2):
        add_wedge(standard, P.labels.index((i,j)), P.labels.index((j,i)), 1)
    omega = schouten(standard, standard)
    assert omega
    # Check the entire family, not only one member for each partial map.
    maps = BD.admissible_maps()
    for tau in maps:
        bivectors,terms,solutions,scales = BD.family(tau)
        r = standard.copy()
        for i,j,a,b,c in terms:
            add_wedge(r, P.labels.index((i,j)), P.labels.index((a,b)), c)
        rows = []
        for k,col in enumerate(solutions):
            lift = {i:c*scales[k] for i,c in r.items()} if k == 0 else {}
            for (i,j),c in zip(combinations(range(20,24),2), col):
                assert (c*scales[k]).denominator == 1
                add_wedge(lift, i, j, int(c*scales[k]))
            assert not any(P.badd(C.L.J.from_B(lift), bivectors[k], -1))
            rows.append(lift)
        for i,j in combinations_with_replacement(range(len(rows)), 2):
            bracket = schouten(rows[i], rows[j])
            if i == j == 0:
                accumulate(bracket, omega, -scales[0]**2)
            assert not bracket
    assert len(maps) == 33

    span = C.L.Span()
    for i,v in enumerate(P.B):
        span.add(P.sparse_column(v), i)
    kernel = list(map(C.L.primitive, span.relations))
    assert len(span) == 252 and len(kernel) == 24
    assert all(not any(C.L.J.from_B(row)) for row in kernel)
    assert C.L.rank(kernel) == 24
    equations = C.L.Span()
    equations.add(omega, 'omega')
    for i,j in combinations_with_replacement(range(24), 2):
        equations.add(schouten(kernel[i], kernel[j]), (i,j))
    assert len(equations) == 300 and len(equations.relations) == 1
    relation = equations.relations[0]
    gram = fmpq_mat(24,24)
    for key,c in relation.items():
        if key != 'omega':
            i,j = key
            gram[i,j] += c
            gram[j,i] += c
    assert gram.det() == 5
    # Coefficient of E23 wedge E24 wedge E25, with one-based matrix labels.
    key = (5,6,7)
    assert [P.labels[i] for i in key] == [(1,2),(1,3),(1,4)]
    assert all(key not in col for col,_ in equations.pivots.values())
    q = C.L.QROW.copy()
    accumulate(q, C.Q.ADDITIONS, 1)
    assert not any(P.badd(C.L.J.from_B(q), P.badd(C.L.source_point(),
                                                C.L.J.from_B(C.Q.ADDITIONS)), -1))
    assert all(key not in schouten(q, k) for k in kernel)
    assert schouten(q,q)[key] == -1225000
    return {'partial_maps_checked':len(maps), 'kernel_rank':len(kernel),
            'quadratic_columns_with_omega_rank':len(equations),
            'relation_symmetric_matrix_determinant':str(gram.det()),
            'obstruction_triple':list(key), 'obstruction':schouten(q,q)[key]}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = {'field':'Q', 'date':'2026-12-12', 'version':'v0.61',
              'yang_baxter':lifted_cone(), 'parameter_cut':cut()}
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: q30 dimension 26, cut lengths 24/46, non-CM, no modified Yang--Baxter lift')
