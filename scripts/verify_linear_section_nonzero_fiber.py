#!/usr/bin/env python3
"""Exact full nonzero extension fibers for a smooth hyperplane of Gr(2,5).

All fifteen zero-restriction directions are retained. Over Q we verify a
universal presentation for every bivector in wedge^2 of the hyperplane's
three-dimensional diagonal stabilizer, and a disconnected non-Cartan fiber.
Equality of full coefficient-equation spans proves equality of ideals; no
truncated jet, finite-field upper bound, or sampled-parameter exhaustiveness
is used. The manuscript proves the complete parameter stratification from
this universal presentation.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import json

import polyvectors as P
import verify_linear_section_restriction as R
import verify_mixed_pj_seventh_local as L

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'linear_section_nonzero_fiber.json'
PAIRS = list(cwr(range(5), 2))
POSITION = {pair: i for i, pair in enumerate(PAIRS)}
# The last three variables, numbered 15,16,17, are a,b,c.
PARAMETERS = (15, 16, 17)


def q(i, j):
    return POSITION[tuple(sorted((i, j)))]


def add(target, source, coefficient=1):
    L.accumulate(target, source, coefficient)
    return target


def monomial(*indices):
    return tuple(sorted(indices))


def encode(polynomial):
    return [[list(m), str(a)] for m, a in sorted(polynomial.items())]


def span(polynomials):
    s = L.Span()
    for i, p in enumerate(polynomials):
        s.add(p, i)
    return s


def equal_spans(left, right, expected):
    a, b = span(left), span(right)
    assert len(a) == len(b) == expected
    assert all(not b.solve(p)[0] for p in left)
    assert all(not a.solve(p)[0] for p in right)


def diagonal(entries):
    result = [{} for _ in range(6)]
    for i, a in enumerate(entries):
        result = [P.add(v, w, a) for v, w in zip(result, P.vf(i, i))]
    return result


def kernel_basis():
    # Reconstruct the globally defined basis using the existing verifier,
    # rather than using a saved numerical certificate as mathematical input.
    rows = R.vanishing_hyperplane_poisson()['symmetric_matrix_basis_B']
    result = [R.from_B({i: F(a) for i, a in row}) for row in rows]
    assert len(result) == 15
    return result


def coefficient_equations(base, kernel, universal=False):
    """The full polynomial coefficients of [pi+k,pi+k]."""
    equations = {}
    bases = base if universal else [base]
    for h, pi in enumerate(bases):
        for i, ki in enumerate(kernel):
            key = monomial(PARAMETERS[h], i) if universal else (i,)
            for target, a in P.sparse_column(P.linearized(pi, ki)).items():
                add(equations.setdefault(target, {}), {key: 2*a})
    for i, j in cwr(range(15), 2):
        key = monomial(i, j)
        for target, a in P.sparse_column(P.linearized(kernel[i], kernel[j])).items():
            add(equations.setdefault(target, {}), {key: a*(1 if i == j else 2)})
    return [p for _, p in sorted(equations.items()) if p]


def straightening_quadrics():
    """The canonical 50 binomials for symmetric rank-one 5x5 matrices.

    For a<=b<=c<=d the standard pairing is q_ad*q_bc. Each other pairing
    contributes its monomial minus this standard monomial.
    """
    result = []
    for i, j in cwr(range(15), 2):
        a, b, c, d = sorted(PAIRS[i]+PAIRS[j])
        standard = monomial(q(a, d), q(b, c))
        current = monomial(i, j)
        if current != standard:
            result.append({current: 1, standard: -1})
    assert len(result) == 50
    assert len(span(result)) == 50
    return result


def universal_generators():
    quadrics = straightening_quadrics()
    changes = ((monomial(q(0, 2), q(2, 3)), 16),
               (monomial(q(1, 2), q(2, 4)), 17))
    changed = []
    for selected, parameter in changes:
        matches = [i for i, p in enumerate(quadrics) if p.get(selected) == 1]
        assert len(matches) == 1
        i = matches[0]
        add(quadrics[i], {monomial(parameter, q(2, 2)): -10})
        changed.append(i)
    # Each row says that both displayed linear forms in a,b,c annihilate q_ij.
    groups = [([(0, 0), (3, 3)], [{15: 1}, {16: 1}]),
              ([(1, 1), (4, 4)], [{15: 1}, {17: 1}]),
              ([(0, 1), (3, 4)], [{15: 1}, {16: 1, 17: 1}]),
              ([(0, 4), (1, 3)], [{15: 1}, {16: 1, 17: -1}]),
              ([(0, 2)], [{16: 1}, {15: 1, 17: 5}]),
              ([(2, 3)], [{16: 1}, {15: 1, 17: -5}]),
              ([(1, 2)], [{17: 1}, {15: 1, 16: -5}]),
              ([(2, 4)], [{17: 1}, {15: 1, 16: 5}])]
    linears = []
    for pairs, forms in groups:
        for pair in pairs:
            index = q(*pair)
            for form in forms:
                linears.append({monomial(index, h): a for h, a in form.items()})
    assert len(linears) == 24
    return quadrics, linears, groups, changed


def specialize(polynomial, parameters):
    result = {}
    for m, a in polynomial.items():
        remaining = []
        for i in m:
            if i >= 15:
                a *= parameters[i-15]
            else:
                remaining.append(i)
        add(result, {tuple(remaining): a})
    return result


def restrict_to_variables(polynomial, allowed):
    return {m: a for m, a in polynomial.items() if all(i in allowed for i in m)}


def square_ideal(indices):
    return [{monomial(i, j): 1} for i, j in cwr(indices, 2)]


def verify_cartan_specialization(parameters, expected_type, extra):
    quadrics, linears, groups, changed = universal_generators()
    a, b, c = parameters
    specialized_linears = [specialize(p, parameters) for p in linears]
    killed = {next(iter(p))[0] for p in specialized_linears if p}
    assert all(len(p) == 1 for p in specialized_linears if p)
    x, y, z = q(0, 3), q(1, 4), q(2, 2)
    allowed = set(range(15))-killed
    assert allowed == {x, y, z}|{q(*pair) for pair in extra}
    quotient = [restrict_to_variables(specialize(p, parameters), allowed) for p in quadrics]
    if b or c:
        # The displayed two generators imply z=0 without taking a radical:
        # z=((d-x)*(x+d)*z+x^2*z)/d^2, d=10b != 0;
        # or the same identity with y and d=10c.
        w, d = (x, 10*b) if b else (y, 10*c)
        assert not span(quotient).solve({(w, w): 1})[0]
        assert not span(quotient).solve({monomial(w, z): 1, (z,): d})[0]
        assert d
        allowed.remove(z)
        quotient = [restrict_to_variables(p, allowed) for p in quotient]
    if expected_type.startswith('fat'):
        n = int(expected_type[3:])
        assert len(allowed) == n
        expected = square_ideal(sorted(allowed))
    elif expected_type == 'line_two_nilpotents':
        assert allowed == {x, y, z}
        expected = square_ideal([x, y])+[{monomial(x, z): 1}, {monomial(y, z): 1}]
    elif expected_type == 'quadric_one_nilpotent':
        if parameters == (0, 0, 1):
            u, v, w, epsilon = q(0, 0), x, q(3, 3), y
        else:
            assert parameters == (0, 1, 0)
            u, v, w, epsilon = q(1, 1), y, q(4, 4), x
        expected = [{monomial(u, w): 1, (v, v): -1}]
        expected += [{monomial(epsilon, i): 1} for i in (u, v, w, epsilon)]
    else:
        raise AssertionError(expected_type)
    equal_spans(quotient, expected, len(expected))
    return {'parameters': list(parameters), 'type': expected_type,
            'coordinates_after_elimination': [list(PAIRS[i]) for i in sorted(allowed)],
            'ideal_after_elimination': [encode(p) for p in expected],
            'scheme_equality': True}


def verify_disconnected_fiber(kernel):
    u = [P.add(a, b) for a, b in zip(P.vf(1, 3), P.vf(0, 4))]
    d = diagonal([0, 4, 0, 0, -4])
    pi = P.wedge(u, d)
    assert not any(P.linearized(pi, pi))
    assert not R.tangency_column(pi, 1)
    assert R.restricted_column(pi, 1)
    equations = coefficient_equations(pi, kernel)
    # Write surviving variables A=q00, D=q01, B=q02, Z=q14, C=q22.
    aa, dd, bb, zz, cc = q(0, 0), q(0, 1), q(0, 2), q(1, 4), q(2, 2)
    linear = [{(q(0, 3),): 1, (zz,): 1}]
    killed = [q(*p) for p in [(0, 4), (1, 1), (1, 2), (1, 3), (2, 3),
                              (2, 4), (3, 3), (3, 4), (4, 4)]]
    linear += [{(i,): 1} for i in killed]
    eq_span = span(equations)
    assert len(eq_span) == 60
    assert all(not eq_span.solve(p)[0] for p in linear)
    def eliminate(polynomial):
        result = {}
        for m, a in polynomial.items():
            indices = []
            for i in m:
                if i in killed:
                    a = 0
                    break
                if i == q(0, 3):
                    i, a = zz, -a
                indices.append(i)
            add(result, {monomial(*indices): a})
        return result
    expected = [{monomial(aa, cc): 1, (bb, bb): -1},
                {monomial(dd, dd): 1, (dd,): 4}]
    expected += [{monomial(zz, i): 1} for i in (aa, bb, cc, zz)]
    expected += [{monomial(dd, i): 1} for i in (bb, cc, zz)]
    equal_spans([eliminate(p) for p in equations], expected, 9)
    # D(D+4)=0 splits the coordinate ring by the Chinese remainder theorem.
    # D=0 gives the fat quadric, D=-4 forces B=C=Z=0 and leaves A free.
    assert F(4) != 0
    return {'u_matrix': [[0, 4, 1], [1, 3, 1]],
            'D_diagonal': [0, 4, 0, 0, -4],
            'restriction_nonzero': True,
            'linear_elimination': [encode(p) for p in linear],
            'surviving_coordinate_order': ['q00', 'q01', 'q02', 'q14', 'q22'],
            'full_fiber_ideal_after_linear_elimination': [encode(p) for p in expected],
            'full_coefficient_span_dimension': 60,
            'quotient_equation_span_dimension': 9,
            'scheme': 'A1 disjoint union Spec C[A,B,C,Z]/(AC-B^2,AZ,BZ,CZ,Z^2)',
            'reduced_component_dimensions': [1, 2],
            'nilradical': 'one-dimensional square-zero module at the quadric vertex',
            'scheme_equality_not_only_radical': True}


def compute():
    kernel = kernel_basis()
    ha = diagonal([1, 0, 0, -1, 0])
    hb = diagonal([0, 1, 0, 0, -1])
    hr = diagonal([1, 1, -4, 1, 1])
    base = [P.wedge(ha, hb), P.wedge(ha, hr), P.wedge(hb, hr)]
    for i, j in cwr(range(3), 2):
        assert not any(P.linearized(base[i], base[j]))
    assert all(not R.tangency_column(pi, 1) for pi in base)
    assert L.rank([R.restricted_column(pi, 1) for pi in base]) == 3
    universal = coefficient_equations(base, kernel, universal=True)
    quadrics, linears, groups, changed = universal_generators()
    equal_spans(universal, quadrics+linears, 74)
    cases = [((1, 2, -1), 'fat2', []),
             ((1, 0, 0), 'line_two_nilpotents', []),
             ((0, 0, 1), 'quadric_one_nilpotent', [(0, 0), (3, 3)]),
             ((0, 1, 0), 'quadric_one_nilpotent', [(1, 1), (4, 4)]),
             ((0, 1, -1), 'fat4', [(0, 1), (3, 4)]),
             ((0, 1, 1), 'fat4', [(0, 4), (1, 3)]),
             ((-5, 0, 1), 'fat3', [(0, 2)]),
             ((5, 0, 1), 'fat3', [(2, 3)]),
             ((5, 1, 0), 'fat3', [(1, 2)]),
             ((-5, 1, 0), 'fat3', [(2, 4)])]
    checked = [verify_cartan_specialization(*case) for case in cases]
    return {'date': '2026-12-06', 'version': 'v0.13', 'field': 'Q',
            'all_kernel_directions': 15, 'finite_field_rank_used': False,
            'matrix_indices_zero_based': True,
            'symmetric_matrix_coordinate_order': [list(p) for p in PAIRS],
            'parameter_variable_numbers': {'a': 15, 'b': 16, 'c': 17},
            'Cartan_diagonals': [[1, 0, 0, -1, 0], [0, 1, 0, 0, -1], [1, 1, -4, 1, 1]],
            'Cartan_restriction_rank': 3,
            'Cartan_universal_coefficient_span_dimension': 74,
            'Cartan_universal_generators': [encode(p) for p in quadrics+linears],
            'deformed_straightening_indices': changed,
            'all_parameter_scheme_identity': True,
            'Cartan_normal_forms_verified': checked,
            'parameter_exhaustiveness_proof': 'The 24 linear equations leave extra coordinates only at the nine listed points of P2; see manuscript.',
            'nonCartan_disconnected_fiber': verify_disconnected_fiber(kernel),
            'all_Poisson_structures_on_Y_classified': False,
            'ambient_component_count_changed': False}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: universal Cartan fibers, nine exceptional projective parameters, and the full disconnected non-Cartan extension fiber')
