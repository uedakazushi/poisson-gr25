#!/usr/bin/env python3
"""All lower Jacobi fibers over the three nonzero nilpotent quadratic lines.

All 16 linear and six constant directions are retained, without a Pfaffian
condition. Polynomial projected minors cover every parameter, exact linear
elimination gives every exceptional residual ideal, and explicit degenerations
identify the crossing fiber. Four further full rank-four components are checked
in all 56 Jacobi directions. All arithmetic is rational or polynomial over Q.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sympy as S

import verify_fourfold_quadratic_classification as C

F, L, P = C.F, C.L, C.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fourfold_nilpotent_corrections.json'
LINEAR, CONSTANT = C.LINEAR, C.CONSTANT
LINES = [
    ({5: 1, 8: -2, 16: -2, 24: -2, 36: -4}, {7: 1}),
    ({5: 1}, {8: Q(1, 2), 16: Q(1, 2), 24: Q(1, 2), 36: 1}),
    ({5: 1, 8: Q(-2, 3), 16: -2}, {8: Q(1, 3), 24: Q(1, 2), 36: 1}),
]
EXTRAS = {
    (1, Q(-10, 7)): [{52: 1, 34: Q(1, 10), 51: Q(1, 2)}],
    (1, Q(2)): [{10: 1}, {39: 1, 32: 1, 20: -1}],
    (2, Q(-1)): [{52: 1, 51: Q(1, 3)}],
    (2, Q(2)): [{39: 1, 32: 1, 20: -1}],
    (2, Q(5)): [{10: 1}, {25: 1, 17: -2}],
}
CONSTANT_KERNEL = {
    (1, Q(-2, 5)): {54: 1, 44: Q(1, 3)},
    (1, Q(2)): {42: 1},
    (2, Q(8, 7)): {54: 1, 44: Q(1, 3)},
    (2, Q(16, 5)): {42: 1},
}
SAMPLES = [
    ('A', 1, Q(-10, 7), {52: 1, 34: Q(1, 10), 51: Q(1, 2)}),
    ('B', 2, Q(2), {39: 1, 32: 1, 20: -1, 44: 1, 54: 3}),
    ('C', 2, Q(5), {10: 1, 25: 1, 17: -2, 42: Q(-8, 3)}),
    ('D', 2, Q(16, 5), {42: 1}),
]


def coefficients(i, value):
    first, second = LINES[i]
    return {j: Q(first.get(j, 0)) + value*Q(second.get(j, 0))
            for j in set(first) | set(second)}


def expand_vector(q):
    return [{m: S.expand(a) for m, a in row.items() if S.expand(a) != 0} for row in q]


def is_zero(q):
    return not any(expand_vector(q))


def encode_coordinates(row, variables):
    return [[i, C.encoded_polynomial(S.expand(a), variables)]
            for i, a in sorted(row.items()) if S.expand(a) != 0]


def parameter_jacobi(coefficients_by_monomial):
    """Exact Schouten identity in any finite polynomial parameter family."""
    keys = list(coefficients_by_monomial)
    equations = {}
    for i, first in enumerate(keys):
        for j in range(i, len(keys)):
            second = keys[j]
            key = tuple(sorted(first + second))
            equations[key] = P.badd(equations.get(key, [{} for _ in P.triples]),
                P.linearized(coefficients_by_monomial[first], coefficients_by_monomial[second]),
                1 if i == j else 2)
    assert all(not any(q) for q in equations.values())


def uniform_ranks(basis, fields):
    t = S.Symbol('t')
    output = []
    found = set()
    exceptional = set(EXTRAS) | set(CONSTANT_KERNEL) | {(1, Q(0))}
    for line, (first_row, second_row) in enumerate(LINES):
        first_q = F.linear_combination(basis, first_row)
        second_q = F.linear_combination(basis, second_row)
        parameter_jacobi({(): first_q, (0,): second_q})
        minors = []
        for kind, indices in [('constant', CONSTANT), ('linear', LINEAR),
                              ('translation', list(range(4)))]:
            if kind == 'translation':
                first = {j: P.sparse_column(P.lie_derivative(fields[j], first_q)) for j in indices}
                second = {j: P.sparse_column(P.lie_derivative(fields[j], second_q)) for j in indices}
            else:
                first = {j: P.sparse_column(P.linearized(first_q, basis[j])) for j in indices}
                second = {j: P.sparse_column(P.linearized(second_q, basis[j])) for j in indices}
            # Reuse the v0.19 projection routine at its base 5 after shifting by 2:
            # the actual reference point is t=7, including on N2.
            shifted = {}
            for j in indices:
                shifted[j] = dict(first[j])
                for key, a in second[j].items():
                    shifted[j][key] = shifted[j].get(key, 0) + 2*a
            rank, columns, determinant = C.projected_minor(shifted, second, indices, t-2)
            minors.append((rank, columns, S.factor(determinant)))
        assert [rank for rank, _, _ in minors] == [6, 12, 4]
        roots = set()
        for _, _, determinant in minors:
            all_roots = S.roots(determinant, t)
            assert sum(all_roots.values()) == S.degree(determinant, t)
            assert all(root.is_Rational for root in all_roots)
            roots.update(all_roots)
        checks = []
        for root in sorted(roots):
            value = Q(str(root))
            key = (line, value)
            q = F.linear_combination(basis, coefficients(line, value))
            d0 = C.derivative_span(q, basis, CONSTANT)
            d1 = C.derivative_span(q, basis, LINEAR)
            translations = L.Span()
            for j, field in enumerate(fields[:4]):
                v = P.lie_derivative(field, q)
                assert not any(P.linearized(q, v))
                translations.add(P.sparse_column(v), j)
            expected_translation = 3 if key in [(1, Q(2)), (2, Q(5))] else 4
            expected_linear = 8 if key == (1, Q(0)) else 11 if key in EXTRAS else 12
            assert len(translations) == expected_translation
            assert len(d1) == expected_linear
            assert len(d0) == (5 if key in CONSTANT_KERNEL else 6)
            if key in CONSTANT_KERNEL:
                expected = F.linear_combination(basis, CONSTANT_KERNEL[key])
                assert not any(P.linearized(q, expected))
            if key in EXTRAS:
                combined = L.Span()
                for field in fields[:4]:
                    combined.add(P.sparse_column(P.lie_derivative(field, q)), len(combined))
                for row in EXTRAS[key]:
                    extra = F.linear_combination(basis, row)
                    assert not any(P.linearized(q, extra))
                    assert combined.add(P.sparse_column(extra), len(combined))[0]
                assert len(combined) == 16-len(d1)
            if key in exceptional:
                found.add(key)
            checks.append({'parameter': str(value), 'constant_rank': len(d0),
                           'linear_rank': len(d1), 'translation_rank': len(translations)})
        output.append({'line': line, 'projected_minor_columns': [v for _, v, _ in minors],
                       'projected_minors_constant_linear_translation': [str(v) for _, _, v in minors],
                       'all_roots_checked': checks})
    assert found == exceptional
    return output


def gaussian_fiber(basis):
    linear_sections = [2, 4, 5, 6]
    def euler(order):
        if len(set(order)) < 3:
            return F.zero()
        sign = (-1)**sum(a > b for i, a in enumerate(order) for b in order[i+1:])
        return P.badd(F.zero(), basis[F.CHOICES.index(tuple(sorted(order)))], sign)
    family = {(): basis[5]}
    for i, section in enumerate(linear_sections):
        family[(i,)] = euler([section, 1, 7])
        family[(4+i,)] = euler([0, section, 7])
    for i, first in enumerate(linear_sections):
        for j, second in enumerate(linear_sections):
            q = euler([first, second, 7])
            if any(q):
                family[(i, 4+j)] = q
    parameter_jacobi(family)
    assert L.rank([P.sparse_column(family[(i,)]) for i in range(8)]) == 8
    assert len(C.derivative_span(basis[5], basis, LINEAR)) == 8
    assert len(C.derivative_span(basis[5], basis, CONSTANT)) == 6
    return {'line': 1, 'parameter': '0', 'fiber': 'Gaussian A8',
            'linear_parameter_rank': 8, 'constant_map_injective': True,
            'full_eight_parameter_Jacobi_identity': True}


def residual_fibers(basis, fields):
    output = []
    for key, extra_rows in EXTRAS.items():
        line, value = key
        highest_row = coefficients(line, value)
        q = F.linear_combination(basis, highest_row)
        d0 = C.derivative_span(q, basis, CONSTANT)
        translations = L.Span()
        for j, field in enumerate(fields[:4]):
            translations.add(P.sparse_column(P.lie_derivative(field, q)), j)
        s = S.symbols('s0:'+str(len(extra_rows)))
        u = S.symbols('u0:'+str(len(d0.relations)))
        variables = s + u
        extra_vectors = [F.linear_combination(basis, row) for row in extra_rows]
        correction = {}
        for i, j in combinations_with_replacement(range(len(s)), 2):
            _, column = d0.solve(P.sparse_column(P.linearized(extra_vectors[i], extra_vectors[j])))
            monomial = s[i]*s[j]*(S.Rational(-1, 2) if i == j else -1)
            for target, a in column.items():
                correction[target] = correction.get(target, 0) + C.scalar(a)*monomial
        for parameter, row in zip(u, d0.relations):
            for target, a in row.items():
                correction[target] = correction.get(target, 0) + C.scalar(a)*parameter
        coordinates = {i: C.scalar(a) for i, a in highest_row.items()}
        for parameter, row in zip(s, extra_rows):
            for i, a in row.items():
                coordinates[i] = coordinates.get(i, 0) + C.scalar(a)*parameter
        for i, a in correction.items():
            coordinates[i] = coordinates.get(i, 0) + a
        beta = F.linear_combination(basis, coordinates)
        jacobi = list({S.expand(a) for row in P.linearized(beta, beta) for a in row.values()}-{S.Integer(0)})
        expected = [s[0]*s[1]] if key == (1, Q(2)) else []
        assert S.groebner(jacobi, *variables, domain=S.QQ) == S.groebner(expected, *variables, domain=S.QQ)
        expected_corrections = {
            (1, Q(-10, 7)): {},
            (1, Q(2)): {44: s[-1]**2/4, 54: 3*s[-1]**2/4, 42: u[0] if u else 0},
            (2, Q(-1)): {},
            (2, Q(2)): {44: s[0]**2, 54: 3*s[0]**2},
            (2, Q(5)): {42: -8*s[-1]**2/3},
        }[key]
        assert {i: S.expand(a) for i, a in correction.items() if S.expand(a)} == expected_corrections
        pfaffian = {m: S.expand(a) for m, a in C.V.pfaffian(beta).items() if S.expand(a) != 0}
        assert (not pfaffian) == (key == (2, Q(-1)))
        output.append({'line': line, 'parameter': str(value),
                       'translation_coordinates': list(translations.selected),
                       'extra_linear_Euler_coordinates': [F.encode(row) for row in extra_rows],
                       'constant_kernel_Euler_coordinates': [F.encode(row) for row in d0.relations],
                       'variables': list(map(str, variables)),
                       'constant_correction': encode_coordinates(correction, variables),
                       'full_residual_ideal': [C.encoded_polynomial(p, variables) for p in expected],
                       'fiber': 'A3 x Spec C[s0,s1,u]/(s0*s1)' if expected else 'A5',
                       'fiber_reduced': True})
    return output


def polynomial_limit(q, variable):
    simplified = [{m: S.cancel(a) for m, a in row.items()} for row in q]
    for row in simplified:
        for a in row.values():
            assert not S.denom(a).has(variable)
    return expand_vector([{m: a.subs(variable, 0) for m, a in row.items()} for row in simplified])


def translate_quadratic(q, vector):
    first = P.lie_derivative(vector, q)
    second = P.lie_derivative(vector, first)
    assert is_zero(P.lie_derivative(vector, second))
    return P.badd(P.badd(q, first), second, Q(1, 2))


def containment_degenerations(basis, coordinates, fields):
    s, u, epsilon = S.symbols('s u epsilon')
    n = F.linear_combination(basis, coefficients(1, Q(2)))
    g = F.linear_combination(basis, LINES[1][1])
    h = F.linear_combination(basis, {39: 1, 32: 1, 20: -1})
    qa = F.linear_combination(basis, {44: 1, 54: 3})
    plus = P.lie_derivative(fields[4], P.lie_derivative(fields[4], n))
    gplus = P.lie_derivative(fields[4], P.lie_derivative(fields[4], g))
    # Half the e derivative is K+(2+t/2)r1 in the semisimple slice.
    assert P.lie_derivative(fields[4], n) == \
        F.linear_combination(basis, {14: 2, 15: 2, 31: 4, 38: 2})
    assert P.lie_derivative(fields[4], g) == \
        F.linear_combination(basis, {15: 1, 31: 2, 38: 1})
    assert P.lie_derivative(fields[3], g) == P.badd(F.zero(), basis[10], Q(-1, 2))
    assert P.lie_derivative(fields[3], P.lie_derivative(fields[3], plus)) == P.badd(F.zero(), basis[42], 12)

    # First crossing branch: pure torus component S1, followed by translation.
    leading = P.badd(n, g, -2*s*epsilon)
    partner = P.badd(plus, gplus, -2*s*epsilon)
    pure = P.badd(leading, partner, u*epsilon**2/6)
    assert is_zero(P.linearized(pure, pure))
    vector = [{} for _ in range(6)]
    vector[3] = {P.Z: 1/epsilon}
    degeneration = translate_quadratic(pure, vector)
    expected = P.badd(P.badd(n, basis[10], s), basis[42], u)
    assert polynomial_limit(degeneration, epsilon) == expand_vector(expected)

    # Second crossing branch: the semisimple resonance (i,t)=(1,3).
    leading2 = P.badd(n, plus, epsilon)
    constant = F.linear_combination(basis, {42: 1, 44: -2*epsilon,
                                           54: -2*epsilon, 55: 4*epsilon**2})
    assert is_zero(P.linearized(leading2, leading2))
    assert is_zero(P.linearized(leading2, constant))
    vector2 = [{} for _ in range(6)]
    vector2[1] = {P.Z: s/6}
    vector2[3] = {P.Z: s/(6*epsilon)}
    degeneration2 = P.badd(translate_quadratic(leading2, vector2),
                            constant, u-s**2/(6*epsilon))
    expected2 = P.badd(P.badd(P.badd(n, h, s), qa, s**2/4), basis[42], u)
    assert polynomial_limit(degeneration2, epsilon) == expand_vector(expected2)

    # Two constant exceptional fibers lie in the old rational models.
    old_r2 = F.linear_combination(basis, {14: -5, 15: 1, 31: 2, 38: 1})
    assert F.linear_combination(basis, coefficients(1, Q(-2, 5))) == \
        P.badd(F.zero(), P.lie_derivative(fields[5], old_r2), Q(-1, 5))
    assert F.linear_combination(basis, coefficients(2, Q(8, 7))) == \
        P.badd(F.zero(), P.wedge(fields[5], fields[6]), Q(-3, 7))
    z_minus_h = [P.add(z, h, -1) for z, h in zip(fields[7], fields[6])]
    assert F.linear_combination(basis, coefficients(2, Q(-1))) == \
        P.badd(F.zero(), P.wedge(fields[5], z_minus_h), Q(1, 4))
    assert F.linear_combination(basis, EXTRAS[(2, Q(-1))][0]) == \
        P.badd(F.zero(), P.wedge(fields[0], z_minus_h), Q(1, 6))
    return {'crossing_first_branch': 'known torus component S1',
            'crossing_second_branch': 'C^(2)_(8,1)',
            'both_degenerations_have_no_parameter_pole_after_cancellation': True,
            'N1_minus_two_fifths_constant_fiber': 'C2^oo',
            'N2_eight_sevenths_constant_fiber': 'C4^oo',
            'N2_minus_one_affine_fiber': 'C7_aff',
            'Nplus_Euler_coordinates': F.encode(coordinates.solve(P.sparse_column(plus))[1])}


def component_certificates(basis, coordinates, fields):
    output = []
    rho_values = []
    lie_pairs = [(4, 5), (4, 6), (5, 6), (4, 7), (5, 7), (6, 7)]
    assert L.rank([P.sparse_column(P.wedge(fields[i], fields[j])) for i, j in lie_pairs]) == 6
    expected_stabilizers = [
        {5: 1, 0: Q(7, 10)}, {5: 1},
        None, {5: 1},
    ]
    for index, (name, line, value, tail) in enumerate(SAMPLES):
        highest_row = coefficients(line, value)
        row = dict(highest_row)
        for i, a in tail.items():
            row[i] = row.get(i, 0)+a
        q = F.linear_combination(basis, row)
        highest = F.linear_combination(basis, highest_row)
        assert not any(P.linearized(q, q)) and C.V.pfaffian(q)
        a, b, c, d = [P.variable(i) for i in range(4)]
        quadratic = P.add(P.mul(a, c), P.mul(b, b), -1)
        if name == 'A':
            factor = P.add(d, quadratic, Q(-30, 7))
            assert C.V.pfaffian(q) == P.add({}, P.mul(factor, factor), Q(-3, 20))
        elif name == 'B':
            assert C.V.pfaffian(q).get(P.Z, 0) == -3
        elif name == 'C':
            expected = P.add(P.add({}, P.mul(a, quadratic), -21), P.mul(a, a), -14)
            assert C.V.pfaffian(q) == expected
        else:
            assert C.V.pfaffian(q) == P.add({}, P.mul(a, a), 3)
        derivative = C.derivative_span(q, basis, range(56))
        orbit = L.Span()
        for i, field in enumerate(fields):
            orbit.add(P.sparse_column(P.lie_derivative(field, q)), i)
        g_dimension = len(orbit)
        stabilizer = list(orbit.relations)
        if name == 'C':
            assert stabilizer == [{3: 1}, {5: 1}]
        else:
            assert [F.encode(v) for v in stabilizer] == [F.encode(expected_stabilizers[index])]
        g_columns = list(orbit.selected)
        orbit.add(P.sparse_column(q), 8)
        assert len(derivative) == 49
        assert (g_dimension, len(orbit)) == ((6, 7) if name == 'C' else (7, 7))
        assert C.degree(q) == 2
        highest_rank = 4 if C.V.pfaffian(highest) else 2
        assert highest_rank == (4 if name == 'A' else 2)
        rho = None
        if name != 'A':
            a = -(value+4)/12
            b = (8-7*value)/60
            assert highest == P.badd(P.badd(F.zero(), P.wedge(fields[5], fields[6]), a),
                                     P.wedge(fields[5], fields[7]), b)
            rho = -b/a
            rho_values.append(rho)
        output.append({'name': name, 'Euler_coordinates': F.encode(row),
                       'full_Jacobi_rank': len(derivative), 'full_tangent_dimension': 7,
                       'G_orbit_dimension': g_dimension, 'G_and_scalar_orbit_dimension': len(orbit),
                       'G_stabilizer_Lie_basis': [F.encode(v) for v in stabilizer],
                       'G_orbit_independent_columns': g_columns,
                       'G_and_scalar_independent_columns': list(orbit.selected),
                       'full_Pfaffian': F.encode(C.V.pfaffian(q)),
                       'highest_quadratic_rank': highest_rank,
                       'highest_Lie_ratio_rho': str(rho) if rho is not None else None,
                       'general_stabilizer_identity_component': 'Ga^2' if name == 'C' else 'Ga',
                       'general_G_isomorphism': 'lambda identical in C*' if name == 'C' else 'single open G orbit'})
    assert rho_values == [Q(-1, 5), Q(-3, 5), Q(-2, 5)]

    # The scalar parameter on component C is recovered in the full G quotient.
    q5 = F.linear_combination(basis, coefficients(2, Q(5)))
    e0 = basis[10]
    e1 = F.linear_combination(basis, {25: 1, 17: -2})
    for vector, weight in [(q5, 2), (e0, 5), (e1, 3), (basis[42], 4)]:
        assert P.lie_derivative(fields[6], vector) == P.badd(F.zero(), vector, weight)
        assert not any(P.lie_derivative(fields[5], vector))
        assert not any(P.lie_derivative(fields[3], vector))
        assert P.lie_derivative(fields[7], vector) == \
            P.badd(F.zero(), vector, 5*(C.degree(vector)-2))
    # In degree one modulo the three translation columns, e0,e1 are independent.
    translated = [P.lie_derivative(field, q5) for field in fields[:4]]
    assert L.rank([P.sparse_column(v) for v in translated]) == 3
    assert L.rank([P.sparse_column(v) for v in translated+[e0,e1]]) == 5
    # On D the two distinct h weights leave exactly the central chart involution.
    qd = F.linear_combination(basis, coefficients(2, Q(16, 5)))
    for vector, weight in [(qd, 2), (basis[42], 4)]:
        assert P.lie_derivative(fields[6], vector) == P.badd(F.zero(), vector, weight)
        assert not any(P.lie_derivative(fields[5], vector))
    return output


def compute():
    basis, coordinates, fields = F.model()
    ranks = uniform_ranks(basis, fields)
    residuals = residual_fibers(basis, fields)
    return {'date': '2026-12-07', 'version': 'v0.20', 'field': 'Q',
            'linear_Euler_indices': LINEAR, 'constant_Euler_indices': CONSTANT,
            'nilpotent_line_affine_coefficients': [[F.encode(a), F.encode(b)] for a, b in LINES],
            'full_parameter_rank_certificates': ranks,
            'Gaussian_exception': gaussian_fiber(basis),
            'exceptional_residual_fibers': residuals,
            'constant_only_exceptional_fibers': [
                {'line': i, 'parameter': str(t), 'constant_direction': F.encode(row)}
                for (i, t), row in CONSTANT_KERNEL.items() if (i, t) not in EXTRAS],
            'containment_degenerations': containment_degenerations(basis, coordinates, fields),
            'new_full_components': component_certificates(basis, coordinates, fields),
            'all_nonzero_nilpotent_covariant_lower_fibers_classified': True,
            'all_fibers_reduced': True,
            'only_reducible_fiber': 'N1(2): two A5 meeting in A4',
            'new_full_component_dimensions': [7, 7, 7, 7],
            'no_exhaustiveness_claim_for_all_fourfold_rank_four_components': True}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: every nilpotent leading fiber; one crossing fiber; four new full rank-four components of dimension seven.')
