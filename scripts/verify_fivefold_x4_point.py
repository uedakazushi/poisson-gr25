#!/usr/bin/env python3
"""Full local cubic obstruction bound at Q000 + E32 + E67.

All 126 Euler directions are retained.  An exact rational cover of the
quadratic obstruction support, followed by complete modular Groebner bases,
proves an upper bound of eight for the full normal tangent cone.  The seven
covering sets are not asserted to be irreducible components or formal branches.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json
import shutil
import subprocess
import time
import sympy as S
from flint import fmpq, fmpq_mpoly_ctx
import verify_fivefold_constant_strata as B

L, P, V = B.L, B.P, B.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_x4_point.json'
PRIME = 32003
T = S.symbols('t0:17')

# Exact defining equations of the seven closed covering sets.
# Each entry also imposes t8=t12 and t15=-branch*t14.
COVER = [{'branch': 2,
  'equations': ['14*t5^2-249*t5*t6+14*t5*t7-3*t6*t7+134*t5*t9-176*t6*t9+68*t7*t9+376*t9^2-37*t5*t10+6*t6*t10+3*t7*t10-244*t9*t10-6*t10^2-75*t5*t12+21*t6*t12-63*t7*t12-442*t9*t12+225*t10*t12+99*t12^2',
                '2*t2*t5-4*t3*t5-2*t4*t5+t1*t9+3*t2*t9-4*t4*t9+2*t5*t9-4*t6*t9+t7*t9+10*t9^2-7*t9*t10-t1*t12-t2*t12-4*t3*t12+2*t4*t12-2*t5*t12+4*t6*t12-t7*t12-13*t9*t12+7*t10*t12+3*t12^2',
                't14',
                't13']},
 {'branch': 2,
  'equations': ['988*t9^2-222*t9*t10-2817*t9*t12+342*t10*t12+1530*t12^2',
                '-17784*t2*t9+35568*t3*t9+17784*t4*t9+1080*t1*t10+7236*t2*t10-7992*t3*t10-8316*t4*t10+6960*t9*t10-3960*t10^2-2691*t1*t12+24849*t2*t12-65844*t3*t12-22158*t4*t12-17342*t9*t12+3747*t10*t12+15249*t12^2',
                '4446*t1*t9+13338*t2*t9-17784*t4*t9-9864*t9*t10-4446*t1*t12-4446*t2*t12-17784*t3*t12+8892*t4*t12+27847*t9*t12+6384*t10*t12-19176*t12^2',
                't14',
                't7-2*t10+4*t12',
                't6-8/9*t9+1/3*t10+1/3*t12',
                't5']},
 {'branch': 2, 'equations': ['t14', 't12', 't9', 't7-2*t10', 't6+1/3*t10', 't5']},
 {'branch': 2,
  'equations': ['19*t10*t13^2+222*t10*t13*t14-72*t13^2*t14+80*t10*t14^2+144*t13*t14^2',
                '-19*t10*t13+1350*t9*t14-110*t10*t14+72*t13*t14',
                '675*t9*t13+56*t10*t13+40*t10*t14+72*t13*t14',
                '50625*t9^2+75*t9*t10-300*t10^2+76*t10*t13-160*t10*t14-288*t13*t14',
                '238200*t9*t10+11100*t10^2-39919*t10*t13+40500*t2*t14-162000*t4*t14-664535*t10*t14+151272*t13*t14-911250*t14^2',
                '-11693400*t9*t10+684600*t10^2+769500*t2*t13-3078000*t4*t13-4870547*t10*t13+3193520*t10*t14-11565414*t13*t14',
                't12',
                't7-18*t9-4*t10',
                't6-15*t9-t10+t14',
                't5',
                't1+3*t2-4*t4-32*t9-7*t10-20*t14']},
 {'branch': 2,
  'equations': ['t13+2*t14',
                't12',
                't10+2*t14',
                't9',
                't7+8*t14',
                't6+3*t14',
                't5',
                't1+19/9*t2-4/9*t4-6*t14']},
 {'branch': 2, 'equations': ['t13', 't12', 't10', 't9', 't7', 't6+t14', 't5', 't1+19/9*t2-4/9*t4']},
 {'branch': 4,
  'equations': ['3*t6*t13-8*t6*t14+3*t13*t14+32*t14^2',
                't12',
                't10',
                't9',
                't7',
                't5',
                't2-1/4*t4']}]


def encode(row):
    return [[list(m) if isinstance(m, tuple) else m, str(a)]
            for m, a in sorted(row.items()) if a]


def digest(value):
    return sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def expression(row):
    return sum(S.Rational(str(a)) * S.prod(T[i] for i in m)
               for m, a in row.items())


def reconstruct():
    E, weights, Q, lie = B.chart_model()
    direction = P.badd(E[32], E[67])
    assert not P.sparse_column(P.linearized(Q[0], direction))
    assert not P.sparse_column(P.linearized(direction, direction))
    p = P.badd(Q[0], direction)
    assert not P.sparse_column(P.linearized(p, p))
    coordinates, D, orbit = L.Span(), L.Span(), L.Span()
    for i, e in enumerate(E):
        coordinates.add(P.sparse_column(e), i)
        D.add(P.sparse_column(P.linearized(p, e)), i)

    def coord(bivector):
        rem, row = coordinates.solve(P.sparse_column(bivector))
        assert not rem
        return row

    orbit_rows = []
    for j, field in enumerate(lie):
        row = coord(P.lie_derivative(field, p))
        if orbit.add(row, j)[0]:
            orbit_rows.append(row)
    Gdim, Grelations = len(orbit), list(orbit.relations)
    row = coord(p)
    assert row == {125: 1, 105: 1, 106: 1, 32: 1, 67: 1}
    assert orbit.add(row, 15)[0]
    orbit_rows.append(row)
    Hdim = len(orbit)
    assert (126-len(D), Gdim, Hdim) == (29, 11, 12)
    matrices = V.POSITIVE_ROOTS + [{(j, i): a for (i, j), a in m.items()}
                                  for m in V.POSITIVE_ROOTS]
    matrices += [{(2, j): 1} for j in [0, 1, 3, 4]]
    matrices += [{(i, i): a for i, a in enumerate(rr)} for rr in V.DIAGONALS]
    stabilizer = []
    for relation in Grelations:
        matrix = S.zeros(5)
        for j, a in relation.items():
            for ij, b in matrices[j].items():
                matrix[ij] += S.Rational(str(a))*b
        stabilizer.append(matrix)
    assert len(stabilizer) == 4
    assert all(a*b == b*a for a in stabilizer for b in stabilizer)
    coefficients = S.symbols('s0:4')
    assert sum((a*b for a, b in zip(coefficients, stabilizer)), S.zeros(5))**3 == S.zeros(5)
    span, normals = L.Span(), []
    for j, rr in enumerate(orbit_rows):
        assert span.add(rr, j)[0]
    for rr in D.relations:
        if span.add(rr, 12+len(normals))[0]:
            normals.append(rr)
    assert len(normals) == 17
    basis = [V.combine(rr, E) for rr in normals]
    target2, coefficient2, correction2 = L.Span(), {}, {}
    for i, j in cwr(range(17), 2):
        rem, lift = D.solve(P.sparse_column(P.linearized(basis[i], basis[j])))
        target2.add(rem, len(target2))
        scale = fmpq(1, 2) if i == j else fmpq(1)
        if lift:
            correction2[i, j] = {k: -scale*a for k, a in lift.items()}
        for k, a in rem.items():
            coefficient2.setdefault(k, {})[i, j] = scale*a
    quadrics = L.reduced_rows(list(coefficient2.values()))
    assert len(quadrics) == len(target2) == 14
    q = list(map(expression, quadrics))
    assert S.expand(q[9] - (T[8]-T[12])**2) == 0
    assert S.expand(q[13] - (2*T[14]+T[15])*(4*T[14]+T[15])) == 0

    # The third-order image correction does not affect this cokernel term.
    # Quotienting by the entire quadratic target span produces genuine
    # initial cubic equations, not arbitrary cubic parts of mixed equations.
    brackets, rhs = {}, {}
    for i, n in enumerate(basis):
        for mon, lift in correction2.items():
            column = {}
            for j, a in lift.items():
                if (i, j) not in brackets:
                    brackets[i, j] = P.sparse_column(P.linearized(n, E[j]))
                L.accumulate(column, brackets[i, j], a)
            L.accumulate(rhs.setdefault(tuple(sorted((i,)+mon)), {}), column, 1)
    coefficient3 = {}
    for mon, column in rhs.items():
        rem, _ = D.solve(column)
        rem, _ = target2.solve(rem)
        for k, a in rem.items():
            coefficient3.setdefault(k, {})[mon] = a
    cubic_span = L.Span()
    for k in range(17):
        for rr in quadrics:
            product = {}
            for m, a in rr.items():
                mm = tuple(sorted(m+(k,)))
                product[mm] = product.get(mm, 0)+a
            cubic_span.add(product, len(cubic_span))
    assert len(cubic_span) == 222
    cubics = []
    for rr in coefficient3.values():
        if cubic_span.add(rr, len(cubic_span))[0]:
            cubics.append(rr)
    assert len(cubics) == 35
    certificate = {
        'point_Euler_coordinates': encode(row),
        'entire_axis_is_Poisson': True,
        'full_linearized_rank': len(D), 'full_tangent_dimension': 29,
        'G_H_orbit_dimensions': [Gdim, Hdim],
        'G_H_stabilizer_Lie_relations': list(map(encode, Grelations)),
        'stabilizer_Lie_matrices': [[[str(a) for a in line] for line in m.tolist()]
                                   for m in stabilizer],
        'G_H_stabilizer_identity_component': 'Ga4',
        'full_H_normal_Euler_coordinates': list(map(encode, normals)),
        'full_H_normal_dimension': 17,
        'quadratic_generators': 14,
        'quadratic_generators_sha256': digest(list(map(encode, quadrics))),
        'quadratic_linear_multiples_rank': 222,
        'additional_initial_cubic_generators': 35,
        'initial_cubic_generators_sha256': digest(list(map(encode, cubics))),
    }
    return certificate, quadrics, cubics


def singular_run(singular, code):
    result = subprocess.run([singular, '-q'], input=code+'\nquit;\n',
                            text=True, capture_output=True, timeout=180)
    assert result.returncode == 0, result.stdout+result.stderr
    assert 'FAIL' not in result.stdout and 'error' not in result.stdout.lower(), result.stdout
    return result.stdout


def quadratic_cover(singular, quadrics):
    names = [str(T[i]) for i in range(17) if i not in (0, 8, 11, 15)]
    data = []
    for branch, indices in [(2, range(6)), (4, [0, 1, 2, 6])]:
        polys = [S.expand(expression(r).subs({T[8]: T[12], T[15]: -branch*T[14]}))
                 for r in quadrics]
        assert all(not (p.free_symbols & {T[0], T[8], T[11], T[15]}) for p in polys)
        code = 'ring r=0,('+','.join(names)+'),dp;\noption(redSB);\n'
        code += 'ideal I='+','.join(str(p).replace('**', '^') for p in polys)+';\nideal G=std(I);\n'
        for j, index in enumerate(indices):
            code += 'ideal P'+str(j)+'='+','.join(COVER[index]['equations'])+';\n'
            code += 'if(size(reduce(I,std(P'+str(j)+')))!=0){print("FAIL-containment");exit;}\n'
        code += 'ideal J=P0;\n'
        for j in range(1, len(indices)):
            code += 'J=intersect(J,P'+str(j)+');\n'
        code += 'J=std(J);int j;for(j=1;j<=size(J);j++){if(reduce(J[j]^3,G)!=0){print("FAIL-cube");exit;}}\n'
        code += 'print("COVER:"+string(size(J)));\n'
        output = singular_run(singular, code)
        count = int(next(s.split(':')[1] for s in output.splitlines() if s.startswith('COVER:')))
        assert count == (24 if branch == 2 else 16)
        data.append({'branch': branch, 'cover_indices': list(indices),
                     'intersection_standard_basis_size': count,
                     'all_generator_cubes_in_original_quadratic_ideal': True,
                     'original_quadratic_ideal_in_every_cover_ideal': True})
    return data


def monomial_dimension(exponents, n):
    supports = {sum(1 << i for i, e in enumerate(m) if e) for m in exponents}
    assert 0 not in supports
    return max(mask.bit_count() for mask in range(1 << n)
               if not any(mask & support == support for support in supports))


def cubic_cover_bounds(singular, cubics):
    ctx = fmpq_mpoly_ctx.get(tuple(map(str, T)))
    cp = [ctx.from_dict({tuple(m.count(i) for i in range(17)): fmpq(a)
                         for m, a in row.items()}) for row in cubics]
    data = []
    for index, entry in enumerate(COVER):
        polys = [S.sympify(f.replace('^', '**'), locals=dict(zip(map(str, T), T)))
                 for f in entry['equations']]
        linear = [f for f in polys if S.total_degree(f) == 1]
        linear += [T[8]-T[12], T[15]+entry['branch']*T[14]]
        higher = [f for f in polys if S.total_degree(f) > 1]
        A, _ = S.linear_eq_to_matrix(linear, T)
        ar, pivots = A.rref()
        free = [i for i in range(17) if i not in pivots]
        dc = fmpq_mpoly_ctx.get(tuple(str(T[i]) for i in free))
        forms = [None]*17
        for i, v in zip(free, dc.gens()):
            forms[i] = v
        for j, i in enumerate(pivots):
            forms[i] = sum((-fmpq(str(ar[j, k]))*forms[k] for k in free), dc.constant(0))
        pp = [ctx.from_dict({m: fmpq(str(a)) for m, a in S.Poly(f, *T).terms()}).compose(*forms)
              for f in higher]
        span, selected = L.Span(), []
        for f in cp:
            g = f.compose(*forms)
            if g and span.add(g.to_dict(), len(span))[0]:
                selected.append(g)
        inputs = pp+selected
        for f in inputs+forms:
            assert all(int(a.denominator) % PRIME for a in f.to_dict().values())
        names = ','.join(str(T[i]) for i in free)
        code = 'ring r='+str(PRIME)+',('+names+'),dp;\noption(redSB);\n'
        code += 'ideal I='+',\n'.join(str(f).replace('**', '^') for f in inputs)+';\n'
        code += 'ideal G=std(I);print("DIM:"+string(dim(G)));print("SIZE:"+string(size(G)));\n'
        code += 'int j;for(j=1;j<=size(G);j++){print("LEAD:"+string(leadexp(G[j])));}\n'
        output = singular_run(singular, code)
        dimension = int(next(s[4:] for s in output.splitlines() if s.startswith('DIM:')))
        size = int(next(s[5:] for s in output.splitlines() if s.startswith('SIZE:')))
        exponents = [list(map(int, s[5:].replace(' ', '').split(',')))
                     for s in output.splitlines() if s.startswith('LEAD:')]
        assert size == len(exponents)
        assert dimension == monomial_dimension(exponents, len(free))
        assert dimension == [8, 8, 8, 6, 6, 6, 7][index]
        data.append({'cover_index': index, 'free_variables': free,
                     'higher_cover_equations': len(pp),
                     'independent_restricted_cubics': len(selected),
                     'all_denominators_prime_to_modulus': True,
                     'modular_standard_basis_size': size,
                     'leading_exponents_sha256': digest(sorted(exponents)),
                     'modular_Krull_dimension': dimension,
                     'dimension_independently_checked_from_monomial_supports': True})
        print('cover', index, 'dimension <=', dimension, flush=True)
    return data


def compute(singular):
    certificate, quadrics, cubics = reconstruct()
    certificate.update({
        'quadratic_closed_cover': COVER,
        'rational_quadratic_cover_verification': quadratic_cover(singular, quadrics),
        'modulus': PRIME,
        'initial_cubic_cover_bounds': cubic_cover_bounds(singular, cubics),
        'normal_tangent_cone_dimension_upper_bound': 8,
        'full_local_dimension_upper_bound': 20,
        'seven_cover_sets_not_asserted_to_be_irreducible_or_formal_branches': True,
        'higher_formal_equations_not_reconstructed': True,
    })
    return certificate


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default=shutil.which('Singular'))
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    if not args.singular:
        parser.error('Singular is required; pass --singular /path/to/Singular')
    start = time.time()
    certificate = compute(args.singular)
    if args.write:
        CERTIFICATE.write_text(json.dumps(certificate, indent=2, ensure_ascii=False)+'\n')
    else:
        assert certificate == json.loads(CERTIFICATE.read_text())
    print('PASS: full H-normal cubic obstruction bound 8; full local dimension <=20; '
          +str(round(time.time()-start, 2))+' seconds.')


if __name__ == '__main__':
    main()
