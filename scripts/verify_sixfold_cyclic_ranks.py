#!/usr/bin/env python3
"""Exact exterior powers in all 143 polynomial cyclic families on Gr(2,5).

The ambient variables, the amplitudes and all free Cartan coordinates
are kept indeterminate in every identity. On the all-D3 cycle the rank-two
claim concerns the corresponding Gaussian branch, not a positive support.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx
import sympy as S

import polyvectors as P
from verify_bd_components import add_torus
from verify_heisenberg_families import gaussian_curve, plucker
from verify_sixfold_cyclic_all import TARGET as SOURCE
from verify_sixfold_cyclic_forests import chart

DEST = Path(__file__).resolve().parents[1] / 'certificates' / 'sixfold_cyclic_ranks.json'
STAR = [Fraction(i, 5) for i in (1, -3, 3, 1, -3, 1)]
D3 = (45, 46, 47, 48, 49)
POINT = (1, 2, 3, 5, 7, 11)


def qq(value):
    z = Fraction(value)
    return fmpq(z.numerator, z.denominator)


def qform(s):
    a, b, c, d, e, f = s
    return 1+a+3*b+c+3*d+3*e+f-5*(a*f-b*e+c*d)


def pfaffians(b):
    def entry(i, j):
        return b[P.pairs.index((i, j))]

    fourth = {}
    for i, j, k, l in combinations(range(6), 4):
        fourth[i, j, k, l] = (entry(i, j)*entry(k, l) - entry(i, k)*entry(j, l)
                              + entry(i, l)*entry(j, k))
    sixth = sum((-1)**(j-1)*entry(0, j)*fourth[tuple(i for i in range(1, 6) if i != j)]
                for j in range(1, 6))
    return sixth, list(fourth.values())


def base_test():
    # Replace af-be+cd by one extra variable in the order-four Pfaffians.
    a, b, c, d, e, f, z = S.symbols('a b c d e f z')
    s = (a, b, c, d, e, f)
    base = add_torus(P.standard(), s)
    sixth, fourth = pfaffians([P.evaluate(v, POINT) for v in base])
    assert S.expand(sixth-44*qform(s)) == 0
    reduced = [S.expand(v).subs({a*f: z+b*e-c*d}) for v in fourth]
    matrix, rhs = S.linear_eq_to_matrix(reduced, (*s, z))
    rows = [0, 1, 2, 3, 10, 11, 12]
    det = int(matrix.extract(rows, range(7)).det())
    assert det == -745360000000
    assert matrix*S.Matrix(STAR+[Fraction(-1, 5)]) == rhs
    star = add_torus(P.standard(), STAR)
    assert any(star) and not any(P.badd(star, gaussian_curve()[0], 2))
    return dict(chart_point=list(POINT), rows=rows, determinant=det,
                solution=list(map(str, STAR+[Fraction(-1, 5)])), gaussian_scale=-2)


def gaussian_test(data):
    # The correction variables are attached to the five factors in this order.
    order = (49, 46, 47, 45, 48)
    signs = (1, 1, 1, 1, -1)
    for j, idx in enumerate(order):
        weight = [int(k in (j, (j+1) % 5))-int(k in ((j+2) % 5, (j+4) % 5))
                  for k in range(5)]
        assert data['rays'][idx][1] == weight
    gauss = {}
    for mask in product([0, 1], repeat=5):
        forms = [plucker(i+2, i+4) if mask[i] else plucker(i, i+1) for i in range(5)]
        value = P.gaussian(forms)
        scale = Fraction(-2)
        for j, bit in enumerate(mask):
            if bit:
                scale *= Fraction(-signs[j], 2)
        support = tuple(sorted(i for i, bit in zip(order, mask) if bit))
        gauss[support] = P.badd([{} for _ in P.pairs], value, scale)
    assert gauss[()] == add_torus(P.standard(), STAR)
    checks = []
    for row in data['classes']:
        indices = row['indices']
        if not set(indices).issubset(D3) or row['cycle']:
            continue
        records = row['corrections_including_rays']
        assert len(records) == 2**len(indices)-1
        tested = set()
        for exponents, terms in records:
            assert set(exponents).issubset({0, 1})
            support = tuple(i for i, bit in zip(indices, exponents) if bit)
            assert support and support not in tested
            assert chart({i: Fraction(x) for i, x in terms}) == gauss[support]
            tested.add(support)
        checks.append(indices)
    assert len(checks) == 7
    return dict(factors=list(order), signs=list(signs), matches=checks)


def family(row, at_star=False):
    # Each monomial in y,z multiplies a bivector in the six x variables.
    n = len(row['indices'])
    s = STAR if at_star else list(map(Fraction, row['cartan']))
    hom = [] if at_star else [list(map(Fraction, h)) for h in row['homogeneous']]
    m = len(hom)
    names = tuple('x'+str(i) for i in range(6)) + tuple('y'+str(i) for i in range(n))
    ctx = fmpq_mpoly_ctx.get(names + tuple('z'+str(i) for i in range(m)))
    free = ctx.gens()[6+n:]
    q = qform([ctx.constant(qq(row0[0]))+sum(t*qq(a) for t, a in zip(free, row0[1:]))
               for row0 in zip(s, *hom)])
    coeff = {(0,)*(n+m): add_torus(P.standard(), s)}
    for i, h in enumerate(hom):
        coeff[(0,)*n + tuple(int(j == i) for j in range(m))] = add_torus(
            [{} for _ in P.pairs], h)
    for powers, terms in row['corrections_including_rays']:
        mon = tuple(powers)+(0,)*m
        assert mon not in coeff and len(mon) == n+m
        coeff[mon] = chart({i: Fraction(x) for i, x in terms})
    fields = [ctx.from_dict({e+mon: qq(value) for mon, field in coeff.items()
                             for e, value in field[i].items()}) for i in range(15)]
    return fields, q


def on_star(row):
    # Affine membership of s_* in the free Cartan family.
    h = [list(map(S.Rational, r)) for r in row['homogeneous']]
    difference = [S.Rational(z)-v for z, v in zip(row['cartan'], STAR)]
    return S.Matrix(h+[difference]).rank() == S.Matrix(h).rank()


def digest(poly):
    terms = [[list(map(int, a)), str(b)] for a, b in poly.terms()]
    return sha256(json.dumps(sorted(terms), separators=(',', ':')).encode()).hexdigest()


def check(row):
    indices = row['indices']
    is_star = on_star(row)
    assert is_star == set(indices).issubset(D3)
    if row['cycle']:
        assert len(indices) == 5 and not row['homogeneous']
        assert is_star == row['forced_zero']
        assert bool(qform(list(map(Fraction, row['cartan'])))) == (not is_star)
        return dict(indices=indices, cycle=True, base_rank=2 if is_star else 6)
    values, q = family(row)
    sixth, fourth = pfaffians(values)
    assert bool(q) == bool(sixth) == (not row['forced_zero'])
    rank = 6 if sixth else 4 if any(fourth) else 2
    assert any(values)
    if is_star:
        fields_star, qstar = family(row, at_star=True)
        assert not qstar and any(fields_star)
        assert not any(pfaffians(fields_star)[1])
    assert (rank == 2) == (is_star and not row['homogeneous'])
    result = dict(indices=indices, cycle=False, generic_rank=rank,
                  star_allowed=is_star, q_degree=int(q.total_degree()) if q else -1,
                  order_four_terms=sum(map(len, fourth)), order_six_terms=len(sixth))
    if q:
        # Exact divisibility over Q[x,y,z]. The second factor uses x,y only.
        residual = sixth/q
        assert q*residual == sixth and not any(residual.degrees()[6+len(indices):])
        result['residual_sha256'] = digest(residual)
    for i, v in enumerate(fourth):
        if v:
            exponent, c = next(v.terms())
            result['fourth_witness'] = [i, list(map(int, exponent)), str(c)]
            break
    return result


def compute():
    data = json.loads(SOURCE.read_text())
    assert tuple(i for i, ray in enumerate(data['rays']) if ray[0] == 'D3') == D3
    assert len(data['classes']) == 149
    assert len({tuple(r['indices']) for r in data['classes']}) == 149
    assert sum(r['forced_zero'] for r in data['classes']) == 77
    base = base_test()
    gaussian = gaussian_test(data)
    rows = [check(r) for r in data['classes']]
    acyclic = [r for r in rows if not r['cycle']]
    distribution = Counter((r['q_degree'], r['generic_rank']) for r in acyclic)
    assert distribution == {(-1, 2): 3, (-1, 4): 73, (0, 6): 33, (1, 6): 33, (2, 6): 1}
    assert Counter(r['base_rank'] for r in rows if r['cycle']) == {2: 1, 6: 5}
    return dict(source_sha256=sha256(SOURCE.read_bytes()).hexdigest(), base=base, gaussian=gaussian,
                distribution=[[degree, rank, count] for (degree, rank), count in sorted(distribution.items())],
                classes=rows)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    cert = compute()
    if args.write:
        DEST.write_text(json.dumps(cert, indent=2, sort_keys=True)+'\n')
    assert cert == json.loads(DEST.read_text())
    print('Verified all 143 polynomial rank loci and six cycle bases.')
