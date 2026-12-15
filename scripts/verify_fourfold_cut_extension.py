#!/usr/bin/env python3
"""Compare Poisson extensions from Y4 to Y6 and to every Y5 in its pencil.

All equations are full Schouten coefficients on the p34 cell.  No truncation
of the 35-dimensional direct extension problem is made.  Initial reductions
are invertible affine eliminations over Q. Only small residual systems are
passed to exact lexicographic Groebner bases.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import factorial
from pathlib import Path
import json

from flint import fmpq
import sympy as S
import polyvectors as P
import verify_intrinsic_fourfold as W
import verify_mixed_pj_seventh_local as L

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / 'certificates' / 'fourfold_cut_extension.json'
CELL = P.X + [[{P.Z: 1}, {}], [{}, {P.Z: 1}]]
PL = [P.add(P.mul(CELL[i][0], CELL[j][1]), P.mul(CELL[i][1], CELL[j][0]), -1)
      for i, j in P.plucker_pairs]
ELL = [P.add(PL[i], PL[j]) for i, j in [(2, 6), (5, 8)]]
INDICES = {6: list(range(10)), 5: [i for i in range(10) if i != 2],
           4: [i for i in range(10) if i not in (2, 5)]}

# Euler coordinates of the named dense-orbit representatives in the paper.
POINTS = """
C2 14=-5 15=1 31=2 38=1 44=1 54=3
C4 1=-27/16 14=7/4 15=1 23=-3/4 31=-1/4 38=1 44=1 54=3
DA 1=1 14=-1/2 15=1 31=-1 38=1
DB 1=1 14=-1/2 15=1 23=-3 31=2 38=1
DC 1=1 7=1 14=1 15=1 31=-1 38=1 49=9 54=9
Q7 1=1 5=19/27 8=-8/27 11=1 16=-56/27 17=7/9 21=1 24=16/27 25=1/9 36=5/27 41=8/27 42=-5/27
E9 1=1 2=1 6=-1 12=1 28=-1
C3_8_a 2=1 6=2 17=-1/2 25=3/4 41=1
C3_8_b 2=1 6=1/4 14=-1/4 31=1 51=-1/2 52=-2
C3_7_ng 2=1 5=-4 6=1 8=3 16=11 20=-6 24=1 32=-9 39=1 40=8 44=-5 54=1
NA 5=1 8=-5/7 16=-5/7 24=-5/7 34=1/10 36=-10/7 51=1/2 52=1
NB 5=1 16=-2 20=-1 24=1 32=1 36=2 39=1 44=1 54=3
NC 5=1 8=1 10=1 16=-2 17=-2 24=5/2 25=1 36=5 42=-8/3
ND 5=1 8=2/5 16=-2 24=8/5 36=16/5 42=1
md 17=8 19=1 20=2 32=4 34=5 35=-8 43=9 44=4 45=-8 48=2 50=-2 51=5 55=1
vt 19=-2/15 35=-8/15 42=1 43=1/3 48=-4/15
dbl 10=1/24 17=-1/8 19=-1/24 20=-1/8 25=1/24 32=1/24 34=-1/24 35=1/24 39=-1/24 41=1/3 48=-1/8 50=-1/24 51=-1/8 52=-1/3
cub 10=-1/40 17=-11/120 19=1/40 20=7/40 25=1/120 32=-1/40 34=-1/120 35=-1/40 39=1/40 41=1/3 48=7/40 50=1/40 51=-11/120 52=-1/3
C3_7_G 0=1 8=2 16=2 19=-1 24=3/2 35=-1/2 36=1 43=5/2 48=1 55=3/2
Z8 7=1 20=1/10 32=2 39=-4 40=1 55=81/10
eta0 14=1 15=-2 23=3/2 31=-4 38=-2 44=1/6 54=1
eta1 14=1 15=1 31=2 38=1 54=1
eta2 14=1 15=-2 31=1/2 38=-2 44=2/3 54=1
""".strip().splitlines()


def euler(n):
    return [P.gaussian(ELL[:6-n] + [PL[i] for i in indices])
            for indices in combinations(INDICES[n], n-1)]


def substitute(poly, n):
    # Restrict the coefficient alone, without discarding normal directions.
    indices = [0, 1, 1, 2, 2, 3] if n == 4 else [0, 1, 1, 2, 3, 4]
    result = {}
    for m, a in poly.items():
        new = [0]*6
        for i, j in enumerate(indices):
            new[j] += m[i]
        new = tuple(new)
        result[new] = result.get(new, 0) + a
    return {m: a for m, a in result.items() if a}


def restrict(bivector, n):
    indices = [0, 1, 3, 5] if n == 4 else [0, 1, 3, 4, 5]
    return [substitute(P.entry(bivector, indices[i], indices[j]), n)
            if j < n else {} for i, j in P.pairs]


def span(columns):
    space = L.Span()
    for i, col in enumerate(columns):
        space.add(col, i)
    return space


def kernel(n):
    ambient = euler(n)
    # The 5-fold Euler basis is ambient and tangent to ell0=0.
    basis = ambient if n == 6 else [restrict(v, 5) for v in ambient]
    assert L.rank([P.sparse_column(v) for v in basis]) == len(basis)
    image = span(P.sparse_column([substitute(p, 4) for p in v]) for v in ambient)
    relations = [L.primitive(r) for r in image.relations]
    assert (len(basis), len(image)) == {5: (126, 121), 6: (252, 217)}[n]
    return [W.linear_combination(basis, r) for r in relations], relations


def logarithmic_field(v):
    # Four times the logarithmic vector field divided by three.
    # Evaluate d/dx of v(d(x-c),-) at x=c, in coordinates a,b,c,x,d.
    def evaluate(k):
        f = P.diff(P.add(P.entry(v, 3, k), P.entry(v, 2, k), -1), 3)
        g = {}
        for m, c in f.items():
            u = m[0], m[1], m[2]+m[3], m[4], 0, 0
            g[u] = g.get(u, 0)+c
        return {u:c for u, c in g.items() if c}
    return [evaluate(i) for i in [0, 1, 2, 4]] + [{}, {}]


def jacobi_rows(basis, pairs):
    rows = {}
    for i, j in pairs:
        column = P.sparse_column(P.linearized(basis[i], basis[j]))
        for key, c in column.items():
            rows.setdefault(key, {})[i, j] = (1 if i == j else 2)*c
    return rows


def quadratic_rows(k):
    return jacobi_rows([None]+k, combinations_with_replacement(range(1, len(k)+1), 2))


def eliminate(rows, n):
    """Index 0 denotes the constant. Return equivalent equations and all lifts."""
    old = [{i: fmpq(1)} for i in range(n+1)]
    steps = []
    while True:
        matrix = span({(0 if i else 1 if j else 2, i, j): v
                       for (i, j), v in row.items()} for row in rows)
        solved = {}
        quadrics = []
        for (degree, i, j), (row, _) in reversed(sorted(matrix.pivots.items())):
            if degree == 2:
                return steps+[[n, len(matrix), 'unit']], None, None
            if degree == 1:
                t = {}
                for (_, _, jj), c in row.items():
                    if jj != j:
                        L.accumulate(t, solved.get(jj, {jj: fmpq(1)}), -c)
                solved[j] = t
            else:
                quadrics.append(row)
        steps.append([n, len(matrix), len(solved)])
        if not solved:
            return steps, quadrics, old

        free = [i for i in range(n+1) if i not in solved]
        new = {i: j for j, i in enumerate(free)}
        linear = [{new[j]: c for j, c in solved.get(i, {i: fmpq(1)}).items()}
                  for i in range(n+1)]
        for m, o in enumerate(old):
            t = {}
            for i, c in o.items():
                L.accumulate(t, linear[i], c)
            old[m] = t
        products, rows = {}, []
        for row in quadrics:
            t = {}
            for (_, i, j), c in row.items():
                if (i, j) not in products:
                    p = {}
                    for ii, a in linear[i].items():
                        for jj, b in linear[j].items():
                            ij = min(ii, jj), max(ii, jj)
                            p[ij] = p.get(ij, 0)+a*b
                    products[i, j] = p
                L.accumulate(t, products[i, j], c)
            if t:
                rows.append(t)
        n -= len(solved)


def lex(expressions, variables):
    if not variables:
        return ['1'] if any(expressions) else []
    gb = S.groebner(expressions, *variables, order='lex', domain=S.QQ)
    return [str(p.as_expr()) for p in gb.polys]


def extension(lift, k, quadrics):
    extra = jacobi_rows([lift]+k, [(0, i) for i in range(len(k)+1)])
    rows = [quadrics.get(key, {}) | extra.get(key, {})
            for key in sorted(quadrics.keys() | extra.keys())]
    steps, residual, lifted = eliminate(rows, len(k))
    if residual is None:
        return dict(steps=steps, lex=['1'])
    z = (1,) + S.symbols('z1:'+str(steps[-1][0]+1))
    equations = [sum(S.Rational(str(c))*z[i]*z[j] for (_, i, j), c in row.items())
                 for row in residual]
    return dict(steps=steps, lex=lex(equations, z[1:]),
                kernel_coefficients=[W.encode(row) for row in lifted[1:]])


def jacobi_jet(lift):
    # Derivative along the two normal coordinates to Y4.
    jac = P.linearized(lift, lift)
    assert not any(substitute(p, 4) for p in jac)
    jet = span(P.sparse_column([substitute(P.diff(p, i), 4) for p in jac])
               for i in [2, 4])
    return len(jet), not any(jac)


def affine_pencil(q, euler_lifts, coordinates, fields, k5, infinity):
    """All flags with ell0+t*ell1 or the separate point ell1."""
    if infinity:
        q = W.exp_action(fields[4], W.exp_action(fields[5],
                         W.exp_action(fields[4], q), -1))
    stab = span(P.sparse_column(P.lie_derivative(x, q)) for x in fields).relations
    z = (1,) + S.symbols('u1:'+str(1+len(stab)))
    t = 0 if infinity else S.Symbol('t')
    assert all(all(j < 4 for j in r) for r in stab)
    a, b, c, d = [sum(S.Rational(str(r.get(j, 0)))*z[i+1]
                      for i, r in enumerate(stab)) for j in range(4)]
    moved = [a+3*t*b+3*t*t*c+t**3*d, b+2*t*c+t*t*d, c+t*d, d]
    lifted = []
    for i in range(20):
        if not any(q):
            break
        err, row = coordinates.solve(P.sparse_column(q))
        assert not err
        coeffs = {j: v*fmpq((-1)**i, factorial(i)) for j, v in row.items()}
        lifted.append(restrict(W.linear_combination(euler_lifts, coeffs), 5))
        q = P.lie_derivative(fields[4], q)
    assert not any(q)
    if infinity:
        lifted = lifted[:1]
    basis = lifted + [k5[i] for i in [4, 3, 2]]
    mon = [t**i for i in range(len(lifted))] + [
        -moved[1]/S.Integer(4), moved[2]/S.Integer(4), moved[3]/S.Integer(4)]
    rows = jacobi_rows(basis, combinations_with_replacement(range(len(basis)), 2))
    eqs = [moved[0]] + [sum(S.Rational(str(v))*mon[i]*mon[j]
                            for (i, j), v in row.items()) for row in rows.values()]
    return dict(translations=[W.encode(r) for r in stab],
                lex=lex(eqs, z[1:]+(() if infinity else (t,))))


def other_families(lifts, coordinates, fields):
    # The Gaussian cone is treated geometrically in the proof.
    lines = {
        'C10': [lifts[i] for i in [0, 1, 2, 6, 7, 11]],
        'C11': lifts[46:56],
        'C9': [W.linear_combination(lifts, {0:4, 10:4, 22:4, 25:-1, 42:-16}),
               W.linear_combination(lifts, {17:1, 41:2, 45:1})],
    }
    aff = P.wedge(P.badd(fields[4], fields[3], -1), P.badd(fields[6], fields[7]))
    err, row = coordinates.solve(P.sparse_column(aff))
    assert not err
    lines['C7_aff'] = [W.linear_combination(lifts, row)]
    tests = {}
    for name, vectors in lines.items():
        pairs = list(combinations_with_replacement(vectors, 2))
        assert all(not any(P.linearized(a, b)) for a, b in pairs)
        tests[name] = len(pairs)
    h = [P.add({}, P.variable(i), c) for i, c in enumerate([3, 1, 1, -1, -1, -3])]
    z = [P.add({}, P.variable(i), 5) for i in range(6)]
    cartan = P.badd(W.zero(), P.wedge(h, z), Fraction(-3, 10))
    assert restrict(cartan, 4) == W.linear_combination(
        W.model()[0], dict(zip(W.TORUS_INDICES, W.CARTAN_DIRECTION)))
    for i in [23, 14, 31, 15, 38]:
        assert not any(P.linearized(cartan, lifts[i]))
    for i, sample in enumerate(W.TORUS_SAMPLES):
        y = W.linear_combination(lifts, dict(zip(W.TORUS_INDICES, sample)))
        assert jacobi_jet(y)[0] == 2
        tests['Z_sample_'+str(i)] = 2
    lie = P.wedge(fields[4], P.badd(fields[6], fields[7], 2))
    err, row = coordinates.solve(P.sparse_column(lie))
    assert not err and jacobi_jet(W.linear_combination(lifts, row))[0] == 2
    tests['C7_Lie_sample'] = 2
    return tests



def compute():
    basis4, coordinates, fields = W.model()
    lifts = [P.badd(W.zero(), v, -1) for v in euler(4)]
    assert [restrict(v, 4) for v in lifts] == basis4
    k5, relations5 = kernel(5)
    k6, relations6 = kernel(6)
    fs = span(P.sparse_column(x) for x in fields)
    log = [fs.solve(P.sparse_column(logarithmic_field(v))) for v in k5]
    assert all(not r for r, _ in log)
    assert [r for _, r in log] == [
        {7: fmpq(-6, 5), 6: 2}, {5: 4}, {3: 4}, {2: 4}, {1: -4}]
    q5, q6 = quadratic_rows(k5), quadratic_rows(k6)
    table = {}
    for line in POINTS:
        name, *terms = line.split()
        row = {int(i): Fraction(v) for i, v in (a.split('=') for a in terms)}
        q = W.linear_combination(basis4, row)
        assert not any(P.linearized(q, q))
        stab = span(P.sparse_column(P.lie_derivative(x, q)) for x in fields)
        y = W.linear_combination(lifts, {i: fmpq(c.numerator, c.denominator)
                                         for i, c in row.items()})
        rank, vanishes = jacobi_jet(y)
        assert (rank == 0) == vanishes
        rec = dict(theta=W.encode(row),
                   stabilizer=[W.encode(L.primitive(r)) for r in stab.relations],
                   jet_rank=rank, euler_poisson=vanishes,
                   five_ell0=extension(restrict(y, 5), k5, q5),
                   six=extension(y, k6, q6))
        if name in ('md', 'vt', 'dbl', 'cub'):
            rec['finite'] = affine_pencil(q, lifts, coordinates, fields, k5, False)
            rec['infinity'] = affine_pencil(q, lifts, coordinates, fields, k5, True)
        table[name] = rec
    assert len(table) == 23
    return dict(date='2026-12-15', version='0.85', cell='p34',
                five_kernel=[W.encode(row) for row in relations5],
                six_kernel=[W.encode(row) for row in relations6],
                scaled_log_fields=[W.encode(r) for _, r in log], cases=table,
                additional_checks=other_families(lifts, coordinates, fields))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--certificate', type=Path, default=CERT)
    args = parser.parse_args()
    result = compute()
    if args.write:
        args.certificate.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    else:
        assert result == json.loads(args.certificate.read_text())
    print('verified Y4 extensions for 23 dense orbits and additional families')


if __name__ == '__main__':
    main()
