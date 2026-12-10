#!/usr/bin/env python3
"""Full zero and nonpositive normal slices at the common boundary b_*.

2026-12-10 / v0.53. Actual algebraic curves and exact nilpotent ribbons,
verified in all 126 intrinsic Euler directions, give the full-ideal
inclusions. Cubic and quartic obstructions then give the reverse inclusions
by Nakayama, as proved in the manuscript. No finite-jet stability is used.
The resulting rings are closed slices, not the whole Poisson germ.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_local as B

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_zero.json'
GROUP_CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_groups.json'
O, J, P, V, L, F = B.O, B.J, B.P, B.V, B.L, B.F
ZERO_IMAGES = (55, 69, 70, 85, 86, 88, 89, 99, 100, 104, 107)
NEGATIVE_IMAGES = (90, 105, 106, 108, 109)


def symrow(row):
    return {i: S.Rational(str(c)) for i, c in row.items()}


def add(row, other, scalar=1):
    for i, c in other.items():
        row[i] = row.get(i, 0)+scalar*c


def encode(row):
    return [[i, str(S.factor(c))] for i, c in sorted(row.items()) if c != 0]


def euler_weights():
    matrix = (1, 1, 0, -1, -1)
    section = [matrix[i]+matrix[j] for i, j in O.G.A.C.SECTION_PAIRS]
    return [2+sum(section[i] for i in four) for four in O.G.A.C.FOURS]


def polynomial_row(row, variables):
    row = {i: S.cancel(c) for i, c in row.items() if c != 0}
    denominator = S.lcm([S.denom(c) for c in row.values()])
    assert denominator.subs(dict.fromkeys(variables, 0)) != 0
    ctx = flint.fmpq_mpoly_ctx.get(tuple(map(str, variables)))
    numerator = {i: ctx.from_dict({m: F(str(c)) for m, c in
                    S.Poly(S.cancel(denominator*f), *variables).terms()})
                 for i, f in row.items()}
    return ctx, numerator, S.factor(denominator)


def exact_family_check(row, variables, E, nilpotent=None, relation=None):
    ctx, numerator, denominator = polynomial_row(row, variables)
    tensor = V.combine(numerator, E)
    jacobi = P.sparse_column(P.linearized(tensor, tensor))
    if nilpotent is not None:
        index, order = nilpotent
        assert all(all(m[index] >= order for m in p.to_dict()) for p in jacobi.values())
    elif relation is not None:
        equation = ctx.from_dict({m: F(str(c)) for m, c in S.Poly(relation, *variables).terms()})
        assert all(not divmod(p, equation)[1] for p in jacobi.values())
    else:
        assert not jacobi
    return {'denominator': str(denominator),
            'denominator_at_origin': str(denominator.subs(dict.fromkeys(variables, 0))),
            'full126_intrinsic_Jacobi_checked': True}


def solve_linear(equations, unknowns, parameter):
    equations = [S.cancel(f) for f in equations if f != 0]
    matrix, rhs = S.linear_eq_to_matrix(equations, unknowns)
    solution = list(next(iter(S.linsolve((matrix, rhs), unknowns))))
    assert not any(f.free_symbols & set(unknowns) for f in solution)
    solution = list(map(S.factor, solution))
    assert all(S.cancel(f) == 0 for f in matrix*S.Matrix(solution)-rhs)
    origin = matrix.subs(parameter, 0)
    pivot_rows = origin.T.rref()[1]
    assert len(pivot_rows) == len(unknowns)
    minor = origin[list(pivot_rows), :].det()
    assert minor != 0
    assert all(S.denom(S.cancel(f)).subs(parameter, 0) != 0 for f in solution)
    return solution, {'rows': len(equations), 'rank': len(unknowns),
                      'pivot_rows': list(pivot_rows), 'minor_at_origin': str(minor)}


def zero_model(E, base, derivative, normals, weights):
    assert tuple(i for i in derivative.selected if weights[i] == 0) == ZERO_IMAGES
    assert tuple(i for i in derivative.selected if weights[i] == -1) == NEGATIVE_IMAGES
    assert [i for i in derivative.selected if weights[i] == -2] == [110]
    assert sum(w == 0 for w in weights) == 17
    names = ('a', 'b')+tuple('y'+str(i) for i in ZERO_IMAGES)
    ctx = flint.fmpq_mpoly_ctx.get(names)
    parameters = ctx.gens()
    row = dict(base)
    add(row, {116: 1}, parameters[0])
    add(row, {118: 1}, parameters[1])
    for y, i in zip(parameters[2:], ZERO_IMAGES):
        add(row, {i: 1}, y)
    tensor = V.combine(row, E)
    jacobi = P.sparse_column(P.linearized(tensor, tensor))
    basis = L.reduced_rows([p.to_dict() for p in jacobi.values()])
    assert len(jacobi) == len(basis) == 18
    variables = S.symbols(' '.join(names))
    local = dict(zip(names, variables))
    polynomials = [S.sympify(str(p).replace('^', '**'), locals=local) for p in jacobi.values()]
    a, b = variables[:2]
    y = {i: variable for i, variable in zip(ZERO_IMAGES, variables[2:])}
    linear = [a-b-y[85], y[86]+y[99]+2*y[104], y[69]+y[89]+y[100]+2*y[107]]
    span = L.Span()
    for p in jacobi.values():
        span.add(p.to_dict(), 0)
    for f in linear:
        remainder, _ = span.solve({m: F(str(c)) for m, c in S.Poly(f, *variables).terms()})
        assert not remainder
    return variables, polynomials, {
        'weight_zero_Euler_dimension': 17, 'zero_orbit_dimension': 4,
        'linear_slice_Euler_indices': list(ZERO_IMAGES)+[116, 118],
        'zero_image_indices': list(ZERO_IMAGES),
        'full_polynomial_equations': list(map(str, polynomials)),
        'linear_equations': list(map(str, linear)),
        'variable_order': list(names), 'full_equation_count': 18}


def simple_zero_branch(E, base, normals, weights):
    source = json.loads(GROUP_CERTIFICATE.read_text())['quartic_weight_point_full_local_ring']['actual_curve']
    t, K = S.symbols('t K')
    whole = {int(i): S.sympify(c, locals={'t': t, 'K': K}) for i, c in source['whole_Euler_row']}
    assert {weights[i] for i in whole} <= {0, 4}
    row = {i: c for i, c in whole.items() if weights[i] == 0}
    equation = S.sympify(source['equation'], locals={'t': t, 'K': K})
    assert S.diff(equation, K).subs({K: 0, t: 0}) == -8
    assert S.Poly(equation.subs(K, 0), t).terms() == [((4,), 1), ((3,), 4)]
    assert all(S.cancel(row.get(i, 0).subs({t: 0, K: 0})-S.Rational(str(base.get(i, 0)))) == 0
               for i in set(row) | set(base))
    difference = row.copy()
    add(difference, symrow(base), -1)
    add(difference, symrow(normals[6]), -t/2)
    add(difference, symrow(normals[7]), -t)
    assert {i for i, c in difference.items() if S.expand(c) != 0} <= set(ZERO_IMAGES)
    check = exact_family_check(row, (K, t), E, relation=equation)
    return {'normal_coordinates': ['t/2', 't'], 'implicit_equation': str(equation),
            'implicit_derivative_K_at_origin': -8, 'implicit_K_order_at_least': 3,
            'whole_zero_Euler_row': encode(row),
            'all_corrections_in_selected_zero_image': True, **check}


def triple_zero_ribbon(variables, polynomials, E, base, normals):
    a, b = variables[:2]
    images = variables[2:]
    g = S.symbols('g')
    unknown1 = S.symbols('u0:11')
    unknown2 = S.symbols('v0:11')
    normal_rows = list(map(symrow, normals))
    base_images = {y: a*normal_rows[6].get(i, 0)+(g-2*a)*normal_rows[7].get(i, 0)
                   for i, y in zip(ZERO_IMAGES, images)}
    substitution = {b: g-2*a}|{y: base_images[y]+g*u for y, u in zip(images, unknown1)}
    equations = [S.expand(f.subs(substitution, simultaneous=True)).coeff(g, 1) for f in polynomials]
    first, first_system = solve_linear(equations, unknown1, a)
    substitution = {b: g-2*a}|{y: base_images[y]+g*u+g*g*v
                                  for y, u, v in zip(images, first, unknown2)}
    equations = [S.expand(f.subs(substitution, simultaneous=True)).coeff(g, 2) for f in polynomials]
    second, second_system = solve_linear(equations, unknown2, a)
    first = {i: f for i, f in zip(ZERO_IMAGES, first) if f != 0}
    second = {i: f for i, f in zip(ZERO_IMAGES, second) if f != 0}
    assert all(f.subs(a, 0) == 0 for f in first.values())
    delta = a*a+a+1
    assert all(S.cancel(16*delta**3*f).is_polynomial(a) for f in list(first.values())+list(second.values()))
    row = symrow(base)
    add(row, normal_rows[6], a)
    add(row, normal_rows[7], g-2*a)
    add(row, first, g)
    add(row, second, g*g)
    check = exact_family_check(row, (a, g), E, nilpotent=(1, 3))
    return first, {'normal_coordinates': ['a', 'g-2*a'],
                   'first_image_corrections': encode(first),
                   'second_image_corrections': encode(second),
                   'first_linear_system': first_system, 'second_linear_system': second_system,
                   'convenient_common_denominator': '16*(a**2+a+1)**3',
                   'Jacobi_divisible_by': 'g^3', **check}


def negative_surface(E, base, normals):
    names = ('a', 'c')+tuple('u'+str(i) for i in range(5))+('v',)
    ctx = flint.fmpq_mpoly_ctx.get(names)
    aa, cc, *unknown = ctx.gens()
    row = dict(base)
    add(row, normals[6], aa)
    add(row, normals[7], -2*aa)
    add(row, normals[8], cc)
    for i, u in zip(NEGATIVE_IMAGES, unknown[:5]):
        add(row, {i: 1}, cc*u)
    add(row, {110: 1}, cc*cc*unknown[5])
    tensor = V.combine(row, E)
    jacobi = P.sparse_column(P.linearized(tensor, tensor))
    variables = S.symbols(' '.join(names))
    a, c, *unknown = variables
    local = dict(zip(names, variables))
    polynomials = list(dict.fromkeys(S.sympify(str(p).replace('^', '**'), locals=local)
                                    for p in jacobi.values()))
    first, system1 = solve_linear([S.expand(f).coeff(c, 1) for f in polynomials], unknown[:5], a)
    substitution = dict(zip(unknown[:5], first))
    second, system2 = solve_linear([S.cancel(S.expand(f).coeff(c, 2).subs(substitution))
                                   for f in polynomials], [unknown[5]], a)
    first = {i: f for i, f in zip(NEGATIVE_IMAGES, first) if f != 0}
    second = {110: second[0]}
    resolved = symrow(base)
    add(resolved, symrow(normals[6]), a)
    add(resolved, symrow(normals[7]), -2*a)
    add(resolved, symrow(normals[8]), c)
    add(resolved, first, c)
    add(resolved, second, c*c)
    check = exact_family_check(resolved, (a, c), E)
    assert all(f.subs(a, 0) == 0 for f in first.values())
    assert second[110].subs(a, 0) == -S.Rational(1, 3)
    return resolved, {'normal_coordinates': ['0', '0', '0', '0', '0', '0', 'a', '-2*a', 'c'],
                       'negative_weight_one_image': encode(first),
                       'negative_weight_two_image': encode(second),
                       'first_linear_system': system1, 'second_linear_system': system2,
                       'whole_Euler_row': encode(resolved), **check}


def nonpositive_ribbon(surface, first_zero, E, normals):
    names = ('a', 'c', 'g')+tuple('z'+str(i) for i in range(6))
    variables = S.symbols(' '.join(names))
    a, c, g, *unknown = variables
    row = surface.copy()
    add(row, symrow(normals[7]), g)
    add(row, first_zero, g)
    add(row, dict(zip(NEGATIVE_IMAGES, unknown[:5])), g*c)
    add(row, {110: unknown[5]}, g*c*c)
    ctx, numerator, _ = polynomial_row(row, variables)
    tensor = V.combine(numerator, E)
    jacobi = P.sparse_column(P.linearized(tensor, tensor))
    equations = []
    for polynomial in jacobi.values():
        terms = {m[:2]+m[3:]: S.Rational(str(v)) for m, v in polynomial.to_dict().items() if m[2] == 1}
        if not terms:
            continue
        coefficient = S.Poly.from_dict(terms, (a, c, *unknown)).as_expr()
        equations.extend(f for _, f in S.Poly(coefficient, c).terms() if f != 0)
    equations = list(dict.fromkeys(equations))
    solution, system = solve_linear(equations, unknown, a)
    resolved = {i: S.cancel(f.subs(dict(zip(unknown, solution)))) for i, f in row.items()}
    check = exact_family_check(resolved, (a, c, g), E, nilpotent=(2, 2))
    return {'normal_coordinates': ['a', 'g-2*a', 'c'],
            'mixed_negative_weight_one_image': encode(dict(zip(NEGATIVE_IMAGES, solution[:5]))),
            'mixed_negative_weight_two_image': encode({110: solution[5]}),
            'mixed_linear_system': system, 'Jacobi_divisible_by': 'g^2', **check}


def initial_witnesses(E, derivative, normals):
    ctx = flint.fmpq_mpoly_ctx.get(('a', 'b', 'c'))
    row = {}
    for x, n in zip(ctx.gens(), normals[6:]):
        add(row, n, x)
    tensors, obstructions = {1: V.combine(row, E)}, {}
    for degree in range(2, 5):
        raw = {}
        for i in range(1, degree//2+1):
            j = degree-i
            L.accumulate(raw, P.sparse_column(P.linearized(tensors[i], tensors[j])),
                         F(1, 2) if i == j else F(1))
        remainder, lift = J.image_projection(raw, derivative)
        tensors[degree] = V.combine({i: -c for i, c in lift.items()}, E)
        obstructions[degree] = remainder
    assert not obstructions[2]
    a, b, c = S.symbols('a b c')
    g, h = 2*a+b, b-2*a
    expressions = {degree: {key: S.sympify(str(p).replace('^', '**')) for key, p in rows.items()}
                   for degree, rows in obstructions.items()}
    third = next(iter(expressions[3].values()))
    third_ratio = S.cancel(third/(c*g*g))
    assert third_ratio.is_Rational and third_ratio != 0
    assert all(S.cancel(f/(c*g*g)).is_Rational for f in expressions[3].values())
    fourth_key, fourth = next((key, f) for key, f in expressions[4].items()
                             if f.subs(c, 0) != 0)
    assert fourth_key not in expressions[3]
    fourth_ratio = S.cancel(fourth/(h*g**3))
    assert fourth_ratio.is_Rational and fourth_ratio != 0
    assert all(f.subs(c, 0) == 0 or S.cancel(f.subs(c, 0)/(h*g**3)).is_Rational
               for f in expressions[4].values())
    return {'quadratic_obstructions_zero': True,
            'cubic_witness': str(S.factor(third)), 'cubic_ratio_to_cg_squared': str(third_ratio),
            'quartic_witness_with_no_cubic_term': str(S.factor(fourth)),
            'quartic_ratio_to_hg_cubed': str(fourth_ratio),
            'zero_slice_first_obstruction_order': 4,
            'Nakayama_matrix_diagonal_at_origin': [str(third_ratio), str(fourth_ratio)]}


def ring_structure():
    g, h, c, z, t = S.symbols('g h c z t')
    variables = (g, h, c)
    def groebner(polys):
        return S.groebner(polys, *variables, order='lex', domain=S.QQ)
    def intersection(first, second):
        basis = S.groebner([z*f for f in first]+[(1-z)*f for f in second],
                           z, *variables, order='lex', domain=S.QQ)
        return [f for f in basis if not f.has(z)]
    full = [c*g*g, h*g**3]
    expected = groebner(full)
    components = [[g*g], [c, h], [c, g**3]]
    actual = intersection(intersection(components[0], components[1]), components[2])
    assert list(groebner(actual)) == list(expected)
    assert list(groebner(intersection([g*g], [c, h*g**3]))) == list(expected)
    assert list(groebner(intersection([h], [g**3]))) == list(groebner([h*g**3]))
    for omitted in range(3):
        remaining = [part for i, part in enumerate(components) if i != omitted]
        assert list(groebner(intersection(*remaining))) != list(expected)
    nil = [c*g, h*g]
    assert list(groebner(intersection([g], [c, h]))) == list(groebner(nil))
    squares = [expected.reduce(S.prod(pair))[1] for pair in combinations_with_replacement(nil, 2)]
    assert list(groebner(full+squares)) == list(groebner(full+[h*h*g*g]))
    assert expected.reduce(h*h*g*g)[1] != 0
    assert all(expected.reduce(S.prod(triple))[1] == 0
               for triple in combinations_with_replacement(nil, 3))
    assert h*g*full[0]-c*full[1] == 0
    assert S.cancel((1-t**3-t**4+t**5)/(1-t)-(1+t+t*t-t**4)) == 0
    return {
        'zero_full_ring': 'C[[g,h]]/(h*g^3)',
        'zero_primary_ideals': [['h'], ['g^3']],
        'zero_dimension_embedding_depth_multiplicity': [1, 2, 1, 4],
        'zero_nilradical': '(h*g)/(h*g^3)', 'zero_nilpotence_index': 3,
        'nonpositive_full_ring': 'C[[g,h,c]]/(c*g^2,h*g^3)',
        'nonpositive_primary_ideals': [['g^2'], ['c', 'h'], ['c', 'g^3']],
        'minimal_prime_ideals': [['g'], ['c', 'h']], 'embedded_prime_ideal': ['c', 'g'],
        'nonpositive_dimension_embedding_depth_multiplicity': [2, 3, 1, 2],
        'nonpositive_Hilbert_numerator_over_one_minus_t_squared': '1+t+t^2-t^4',
        'nonpositive_nilradical_generators': ['c*g', 'h*g'],
        'nonpositive_nil_square_generator': 'h^2*g^2', 'nonpositive_nilpotence_index': 3,
        'generic_multiplicities_on_plane_and_line': [2, 1],
        'scope': 'zero and nonpositive closed normal slices only; not the whole Poisson germ'}


def compute():
    E, base, derivative, normals = B.normal_model()
    assert not any(P.linearized(V.combine(base, E), V.combine(base, E)))
    weights = euler_weights()
    assert all({weights[i] for i in normal} == {w} for normal, w in zip(normals, B.WEIGHTS))
    variables, polynomials, raw = zero_model(E, base, derivative, normals, weights)
    first_zero, triple = triple_zero_ribbon(variables, polynomials, E, base, normals)
    surface, negative = negative_surface(E, base, normals)
    ribbon = nonpositive_ribbon(surface, first_zero, E, normals)
    dependencies = [Path(__file__), Path(B.__file__), Path(O.__file__), Path(J.__file__), GROUP_CERTIFICATE]
    return {
        'date': '2026-12-10', 'version': '0.53', 'field': 'Q',
        'source_sha256': {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                          for path in dependencies},
        'base_Euler': O.G.encode(base), 'normal_Euler_basis': list(map(O.G.encode, normals)),
        'coordinates': {'a': 'x6', 'b': 'x7', 'c': 'x8', 'g': '2*a+b', 'h': 'b-2*a'},
        'full_zero_Euler_input': raw, 'simple_zero_branch': simple_zero_branch(E, base, normals, weights),
        'triple_zero_ribbon': triple, 'negative_surface': negative,
        'nonpositive_double_ribbon': ribbon, 'initial_witnesses': initial_witnesses(E, derivative, normals),
        'full_slice_rings_by_actual_inclusions_and_Nakayama': ring_structure(),
        'negative_surface_full_normal_prime': ['x0', 'x1', 'x2', 'x3', 'x4', 'x5', '2*x6+x7'],
        'negative_surface_minimality_uses_existing_full_transverse_dimension': 2,
        'negative_surface_reduced_formal_branch_dimension_with_orbit': 15,
        'whole_Poisson_primary_structure_claimed': False,
        'whole_Poisson_generic_multiplicity_inferred_from_closed_slice': False,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: exact zero slice (h*g^3), exact nonpositive slice (c*g^2,h*g^3), '
          'actual full126 curves/ribbons, primary/nil structures, and a regular negative formal surface.')


if __name__ == '__main__':
    main()
