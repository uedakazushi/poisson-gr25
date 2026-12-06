#!/usr/bin/env python3
"""Pure cubic reduced classification and a smooth nine-dimensional component.

The full pure-cubic Jacobi ideal has exactly three geometric minimal primes,
of dimensions 6, 5 and 4.  The last has an open orbit whose complete lower
correction fiber consists of actual translations.  Adding Theta1 gives a
new full smooth nine-dimensional component, with general stabilizer mu3.
The entire degree-at-most-three problem is not claimed to be exhausted.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import sympy as S

import verify_fourfold_rank_two_degree as V

F, L, P = V.F, V.L, V.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fourfold_cubic_classification.json'
CUBIC = [0, 2, 3, 4, 6, 11, 12, 13, 21, 26, 27, 28]
PLUS = {2: 1, 6: -1}
MINUS = {12: 1, 28: -1}
PURE_POINT = PLUS | MINUS
FULL_POINT = {1: 1} | PURE_POINT


def rational(a):
    return S.Rational(str(a))


def poly(row, x):
    return S.expand(sum(rational(a)*x[i]*x[j] for (i, j), a in row.items()))


def singular_polynomial(f, variables):
    return '+'.join('('+str(a)+')'+''.join('*'+str(x)+'^'+str(e)
                   for x, e in zip(variables, m) if e)
                   for m, a in S.Poly(f, *variables).terms()) or '0'


def encoded(row):
    return [[i, str(a)] for i, a in sorted(row.items()) if a]


def model():
    basis, coordinates, fields = F.model()
    assert [i for i, b in enumerate(basis) if V.degree(b) == 3] == CUBIC
    cubic = [basis[i] for i in CUBIC]
    rows = L.reduced_rows(F.coefficient_equations(cubic))
    assert len(rows) == 8
    x = S.symbols('x0:12')
    equations = [poly(row, x) for row in rows]
    gaussian = L.reduced_rows(rows+V.R.pfaffian_equations(cubic))
    assert len(gaussian) == 18
    # The existing independent construction identifies these 18 equations
    # with all rank-one minors of the 3 by 4 Euler matrix.
    assert V.cubic_scheme(basis)['ideal_equals_3_by_4_rank_one_minors']
    matrices = []
    for field in fields[4:7]:
        action = S.zeros(12)
        for j, i in enumerate(CUBIC):
            remainder, row = coordinates.solve(P.sparse_column(P.lie_derivative(field, basis[i])))
            assert not remainder and set(row) <= set(CUBIC)
            for k, a in row.items():
                action[CUBIC.index(k), j] = rational(a)
        matrices.append(action)
    e, f, h = matrices
    assert e**6 == f**6 == S.zeros(12)
    s0, s1, s2, s3, t, r = S.symbols('s0 s1 s2 s3 t r')
    exp_e = sum((t**k*e**k/S.factorial(k) for k in range(6)), S.zeros(12))
    exp_f = sum((r**k*f**k/S.factorial(k) for k in range(6)), S.zeros(12))
    indices = [0, 2, 6, 11]
    l4 = S.Matrix([dict(zip(indices, [s0, s1, s2, s3])).get(i, 0) for i in CUBIC])
    map5 = S.expand(exp_e*l4)
    pencil = S.Matrix([s0*PLUS.get(i, 0)+s1*MINUS.get(i, 0) for i in CUBIC])
    map4 = S.expand(exp_e*exp_f*pencil)
    for image in [map5, map4]:
        assert all(S.expand(poly(row, image)) == 0 for row in rows)
    assert set(CUBIC[i] for i in range(12) if (f*l4)[i]) <= set(indices)
    assert map5.jacobian([s0, s1, s2, s3, t]).subs(
        {s0: 1, s1: 0, s2: 0, s3: 1, t: 0}).rank() == 5
    assert map4.jacobian([s0, s1, t, r]).subs(
        {s0: 1, s1: 1, t: 0, r: 0}).rank() == 4
    return {'basis': basis, 'coordinates': coordinates, 'fields': fields,
            'x': x, 'rows': rows, 'equations': equations,
            'gaussian': [poly(row, x) for row in gaussian],
            'parameters5': [s0, s1, s2, s3, t], 'map5': list(map5),
            'parameters4': [s0, s1, t, r], 'map4': list(map4)}


def pure_radical(data, singular):
    x = data['x']
    lines = ['option(redSB);']
    for dimension in [5, 4]:
        params = data['parameters'+str(dimension)]
        variables = params+list(x)
        lines += ['ring r'+str(dimension)+'=0,('+','.join(map(str, variables))+'),dp;',
                  'ideal Graph'+str(dimension)+'='+','.join(singular_polynomial(
                      a-b, variables) for a, b in zip(x, data['map'+str(dimension)]))+';',
                  'ideal K'+str(dimension)+'=eliminate(Graph'+str(dimension)+','+
                      '*'.join(map(str, params))+');']
    lines += ['ring r=0,('+','.join(map(str, x))+'),dp;',
              'ideal B=imap(r5,K5);ideal C=imap(r4,K4);',
              'ideal I='+','.join(singular_polynomial(q, x) for q in data['equations'])+';',
              'ideal A='+','.join(singular_polynomial(q, x) for q in data['gaussian'])+';',
              'ideal G=std(I);A=std(A);B=std(B);C=std(C);',
              'print("IDIM="+string(dim(G)));print("IGB="+string(size(G)));',
              'print("ADIM="+string(dim(A)));print("BDIM="+string(dim(B)));print("CDIM="+string(dim(C)));',
              'print("BGB="+string(size(B)));print("CGB="+string(size(C)));',
              'ideal R=std(intersect(intersect(A,B),C));',
              'print("RGB="+string(size(R)));print("IINR="+string(size(reduce(G,R))));',
              'ideal N=reduce(R,G);print("N="+string(size(N)));',
              'int i;int nonzeroSquare=0;int failedCube=0;poly p;',
              'for(i=1;i<=size(N);i++){p=reduce(N[i]^2,G);if(p!=0){nonzeroSquare++;}',
              'if(reduce(p*N[i],G)!=0){failedCube++;}}',
              'print("NONZERO_SQUARE="+string(nonzeroSquare));print("FAILED_CUBE="+string(failedCube));']
    point = {x[i]: PURE_POINT.get(j, 0) for i, j in enumerate(CUBIC)}
    lines += ['ideal Eval=B;']
    for variable, value in point.items():
        lines += ['Eval=subst(Eval,'+str(variable)+','+str(value)+');']
    lines += ['print("C_NOT_B="+string(size(std(Eval))));',
              'print("CUBIC_RADICAL_PASS");quit;']
    with tempfile.TemporaryDirectory(prefix='fourfold-cubic-') as temporary:
        path = Path(temporary)/'verify.sing'
        path.write_text('\n'.join(lines)+'\n')
        run = subprocess.run([singular, '-q', str(path)], text=True,
                             capture_output=True, timeout=120)
    output = run.stdout+'\n'+run.stderr
    assert run.returncode == 0 and 'CUBIC_RADICAL_PASS' in output, output
    assert not re.search(r'\?\s|error|undefined', output, re.I), output
    values = dict((a, int(b)) for a, b in re.findall(r'^(\w+)=(-?\d+)$', output, re.M))
    expected = {'IDIM': 6, 'IGB': 115, 'ADIM': 6, 'BDIM': 5, 'CDIM': 4,
                'BGB': 49, 'CGB': 24, 'RGB': 71, 'IINR': 0, 'N': 59,
                'FAILED_CUBE': 0, 'C_NOT_B': 1}
    assert all(values[k] == v for k, v in expected.items()), values
    assert values['NONZERO_SQUARE'] > 0
    return {'geometric_prime_dimensions': [6, 5, 4], 'computation': values,
            'prime_construction': 'rank-one matrix ideal and two kernels of polynomial maps',
            'each_reduced_radical_generator_cubed_is_in_Jacobi': True,
            'ideal_equals_radical': False,
            'input_sha256': hashlib.sha256('\n'.join(lines).encode()).hexdigest()}


def cubic_point_data(data):
    basis, coordinates, fields = data['basis'], data['coordinates'], data['fields']
    q = F.linear_combination(basis, PURE_POINT)
    beta = F.linear_combination(basis, FULL_POINT)
    assert not any(P.linearized(q, q))
    assert not any(P.linearized(q, basis[1]))
    assert not any(P.linearized(basis[1], basis[1]))
    output = {}
    for name, point in [('pure', q), ('quartic', beta)]:
        derivative = L.Span()
        for i, b in enumerate(basis):
            derivative.add(P.sparse_column(P.linearized(point, b)), i)
        orbit = [P.sparse_column(P.lie_derivative(v, point)) for v in fields]
        assert len(derivative) == 47 and L.rank(orbit) == 8
        assert V.R.pfaffian(point)
        assert L.rank(orbit+[P.sparse_column(basis[1])]) == 9
        h_dimension = L.rank(orbit+[P.sparse_column(point)])
        assert h_dimension == (8 if name == 'pure' else 9)
        output[name] = {'Jacobi_rank': 47, 'full_tangent_dimension': 9,
                        'G_orbit_dimension': 8, 'H_orbit_dimension': h_dimension,
                        'orbit_plus_Theta1_dimension': 9,
                        'Jacobi_independent_directions': derivative.selected}
    degrees = [V.degree(b) for b in basis]
    ranks = [L.rank([P.sparse_column(P.linearized(q, b)) for b, d in zip(basis, degrees)
                     if d == degree]) for degree in range(5)]
    assert ranks == [6, 16, 17, 8, 0]
    translations = [P.sparse_column(P.lie_derivative(v, q)) for v in fields[:4]]
    assert L.rank(translations) == 4
    assert all(not any(P.linearized(q, P.lie_derivative(v, q))) for v in fields[:4])
    # The third-degree quotient by the derivatives of Theta1 is equivariant.
    translation1 = L.Span()
    for i, v in enumerate(fields[:4]):
        translation1.add(P.sparse_column(P.lie_derivative(v, basis[1])), i)
    assert len(translation1) == 4 and translation1.solve(P.sparse_column(q))[0]
    residual = {2: 2, 28: -2}
    difference = P.badd(q, F.linear_combination(basis, residual), -1)
    assert not translation1.solve(P.sparse_column(difference))[0]
    # Weyl sends q+ to q-, and q- to -q+.  Combined with h(i) and
    # the central chart scalar i, this sends beta to -beta.
    def weyl(point):
        return F.exp_action(fields[4], F.exp_action(fields[5], F.exp_action(fields[4], point), -1))
    assert weyl(F.linear_combination(basis, PLUS)) == F.linear_combination(basis, MINUS)
    assert weyl(F.linear_combination(basis, MINUS)) == F.linear_combination(basis, {i: -a for i, a in PLUS.items()})
    assert weyl(basis[1]) == basis[1]
    for row, weight in [(PLUS, 3), (MINUS, -3)]:
        point = F.linear_combination(basis, row)
        assert P.lie_derivative(fields[6], point) == P.badd(F.zero(), point, weight)
    output['fixed_highest_pure_fiber'] = {'dimension': 4, 'scheme': 'A4 of actual translations',
                                         'homogeneous_Jacobi_ranks': ranks,
                                         'translation_quadratic_rank': 4}
    output['quartic_cubic_quotient'] = encoded(residual)
    return output


def five_root_automorphisms():
    """Enumerate all 60 images of an ordered projective triple over Q(sqrt(-3))."""
    K = S.QQ.algebraic_field(S.sqrt(-3))
    zero, one = K.zero, K.one
    omega = K.from_sympy((-1+S.sqrt(-3))/2)
    roots = [(one, zero), (zero, one), (one, one), (omega, one), (omega*omega, one)]
    def det(a, b):
        return a[0]*b[1]-a[1]*b[0]
    def equal(a, b):
        return det(a, b) == zero
    matrices = []
    triples_checked = 0
    for a, b, c in permutations(roots, 3):
        triples_checked += 1
        alpha, beta = det(c, b), det(a, c)
        matrix = (alpha*a[0], beta*b[0], alpha*a[1], beta*b[1])
        if all(any(equal((matrix[0]*p[0]+matrix[1]*p[1],
                          matrix[2]*p[0]+matrix[3]*p[1]), q) for q in roots) for p in roots):
            matrices.append(matrix)
    assert triples_checked == 5*4*3 == 60
    assert len(matrices) == 6
    diagonal = [m for m in matrices if m[1] == m[2] == zero]
    antidiagonal = [m for m in matrices if m[0] == m[3] == zero]
    assert len(diagonal) == len(antidiagonal) == 3
    expected = [one, omega, omega*omega]
    assert set(m[0]/m[3] for m in diagonal) == set(expected)
    assert set(m[1]/m[2] for m in antidiagonal) == set(expected)
    return {'ordered_triples_checked': triples_checked, 'PGL2_stabilizer_order': 6,
            'projective_transformations': 'z -> omega^k z and z -> omega^k/z; k=0,1,2',
            'binary_quintic': '2*u*v*(u^3-v^3)',
            'SL2_eigenvalue_square': {'rotations': 1, 'reflections': -1},
            'full_general_stabilizer': 'mu3', 'general_scalar_isomorphism': 'mu=+lambda or mu=-lambda'}


def generic_b5_fiber(data):
    """All fixed-highest corrections over the geometric generic point of B5.

    This is an exact fiber computation over Q(t), proved using polynomial
    kernel identities and nonzero minors at t=2.  No assertion is made at
    the finitely many excluded special parameters or boundary strata.
    """
    basis, fields = data['basis'], data['fields']
    q0 = F.linear_combination(basis, {0: 1, 11: 1})
    q1 = F.linear_combination(basis, {2: 1, 6: 1})
    n0 = F.linear_combination(basis, {9: 3, 14: -1, 15: -1})
    n1 = F.linear_combination(basis, {5: -1, 8: 1, 16: 3})
    assert not any(P.linearized(q0, q0))
    assert not any(P.linearized(q0, q1))
    assert not any(P.linearized(q1, q1))
    assert not any(P.linearized(q0, n0))
    assert not any(P.linearized(q1, n1))
    mixed = P.badd(P.linearized(q0, n1), P.linearized(q1, n0))
    assert not any(mixed)
    q, n = P.badd(q0, q1, 2), P.badd(n0, n1, 2)
    translations = [P.sparse_column(P.lie_derivative(v, q)) for v in fields[:4]]
    assert L.rank(translations) == 4
    assert L.rank(translations+[P.sparse_column(n)]) == 5
    degrees = [V.degree(b) for b in basis]
    ranks = []
    witnesses = []
    maps = []
    for degree in [0, 1, 2]:
        columns = [P.sparse_column(P.linearized(q, b)) for b, d in zip(basis, degrees) if d == degree]
        span = L.Span()
        for i, column in zip([i for i, d in enumerate(degrees) if d == degree], columns):
            span.add(column, i)
        ranks.append(len(span)); witnesses.append(span.selected); maps.append(columns)
    assert ranks == [6, 16, 16]
    assert L.rank(maps[1]+[P.sparse_column(P.linearized(n, n))]) == 17
    levi = [P.sparse_column(P.lie_derivative(v, q)) for v in fields[4:]]
    assert L.rank(levi) == 4
    assert L.rank(levi+[P.sparse_column(q1)]) == 5
    return {'highest_family': 'Theta0+t*(Theta2+Theta6)+Theta11',
            'normal_quadratic': '-t*Theta5+t*Theta8+3*Theta9-Theta14-Theta15+3*t*Theta16',
            'field': 'Q(t), followed by geometric generic base change',
            'all_parameter_kernel_identity': True, 'minor_specialization': 2,
            'constant_linear_quadratic_Jacobi_ranks': ranks,
            'independent_Euler_directions': witnesses,
            'linear_Jacobi_augmented_by_normal_square_rank': 17,
            'Levi_plus_parameter_rank': 5,
            'whole_fixed_highest_fiber': 'A4 times Spec K[epsilon]/(epsilon^2)',
            'special_parameters_and_boundary_fibers': 'not classified'}


def compute(singular):
    data = model()
    result = {'date': '2026-12-07', 'version': 'v0.21', 'field': 'Q',
              'pure_cubic_indices': CUBIC,
              'pure_cubic_Jacobi_equations': [str(p) for p in data['equations']],
              'polynomial_maps': {str(d): {'parameters': list(map(str, data['parameters'+str(d)])),
                                         'Euler_coordinates': list(map(str, data['map'+str(d)]))}
                                  for d in [5, 4]},
              'pure_cubic_radical': pure_radical(data, singular),
              'new_component': cubic_point_data(data),
              'stabilizer_and_isomorphism': five_root_automorphisms(),
              'generic_B5_lower_fiber': generic_b5_fiber(data),
              'scope': 'Pure cubic reduced exhaustiveness; new full E9; full lower fiber on the open B4 orbit and at geometric generic B5. Special and Gaussian cubic lower fibers are open.'}
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default=shutil.which('Singular'))
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    if not args.singular:
        parser.error('Use --singular /path/to/Singular')
    result = json.loads(json.dumps(compute(args.singular)))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: pure cubic three geometric primes, smooth full E9, full translation fiber, mu3 stabilizer and scalar isomorphism')


if __name__ == '__main__':
    main()
