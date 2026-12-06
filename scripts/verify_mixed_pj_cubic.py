#!/usr/bin/env python3
"""Complete ordinary third-order jet obstruction on the central P_J pencil.

All calculations are over Q(u), or over Q(u,v) for the direction [1:v].
The full character-2chi kernel has dimension eight and the character-3chi
kernel is zero. Hence the eight variables used here include EVERY possible
second-order contribution to the third-order 3chi obstruction.

The resulting three projective directions classify extendability through
ordinary order three only. They neither classify infinite formal arcs nor
exclude ramified normal-cone directions. No fourth- or higher-order model
is used as input. Requires SymPy and python-flint.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json

import polyvectors as P
from rational_functions import rational_function_field
from verify_borel_reduction import BWEIGHTS
import verify_mixed_pj_relative as J

CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'mixed_pj_cubic.json'
K, u = J.K, J.u
R = K.poly_ring('x', 'y', *[f'z{i}' for i in range(8)])
x, y, *zs = R.gens
CHI = (1, 2)


def character(weight):
    return (sum(a*b for a, b in zip(weight, J.HA))+1,
            sum(a*b for a, b in zip(weight, J.HB))+7)


def embed(value):
    return value if R.of_type(value) else R.ring.ground_new(K.convert(value))


def accumulate(target, source, scalar):
    for index, coefficient in source.items():
        value = target.get(index, 0)+scalar*coefficient
        if value:
            target[index] = value
        elif index in target:
            del target[index]


def polynomial_bivector(row):
    result = [{} for _ in P.pairs]
    for index, coefficient in row.items():
        result = P.badd(result, P.B[index], embed(coefficient))
    return result


def encode_coefficient(value):
    value = K.convert(value)
    result = [[[int(m[0]), str(c)] for m, c in sorted(value.numer.items())],
              [[int(m[0]), str(c)] for m, c in sorted(value.denom.items())]]
    def decode(poly):
        return sum((K.convert(Fraction(c))*u**m for m, c in poly), K.zero)
    assert decode(result[0])/decode(result[1]) == value
    return result


def encode_polynomial(poly):
    """Coefficient data, never a parse of PolyElement.__str__()."""
    result = [[list(m), encode_coefficient(c)] for m, c in sorted(poly.items())]
    decoded = R.zero
    for monomial, coefficient in result:
        def part(terms):
            return sum((K.convert(Fraction(c))*u**m for m, c in terms), K.zero)
        term = embed(part(coefficient[0])/part(coefficient[1]))
        for variable, exponent in zip(R.gens, monomial):
            term *= variable**exponent
        decoded += term
    assert decoded == poly
    return result


def digest(value):
    return sha256(json.dumps(value, separators=(',', ':'), sort_keys=True).encode()).hexdigest()


class LinearImage:
    """A fixed exact image complement, retaining lifts to B generators."""
    def __init__(self, q, indices):
        self.pivots, self.selected = {}, []
        for index in indices:
            vector = {r: K.convert(c) for r, c in
                      P.sparse_column(P.linearized(q, P.B[index])).items()}
            relation = {index: K.one}
            for row, (old, old_relation) in self.pivots.items():
                a = vector.get(row, K.zero)
                if a:
                    accumulate(vector, old, -a)
                    accumulate(relation, old_relation, -a)
            if vector:
                row = min(vector)
                a = vector[row]
                self.pivots[row] = ({r: c/a for r, c in vector.items()},
                                    {i: c/a for i, c in relation.items()})
                self.selected.append(index)

    def project_lift(self, vector):
        vector, lift = vector.copy(), {}
        for row, (old, old_relation) in self.pivots.items():
            a = vector.get(row, R.zero)
            if a:
                accumulate(vector, {r: embed(c) for r, c in old.items()}, -a)
                accumulate(lift, {i: embed(c) for i, c in old_relation.items()}, a)
        return vector, lift


def row_elimination(rows, field):
    """Eliminate eight z columns; column 8 is the affine constant term."""
    pivots, selected, pivot_values, residuals = {}, [], [], []
    for index, original in enumerate(rows):
        row = original.copy()
        for j, old in pivots.items():
            a = row.get(j, field(0))
            if a:
                accumulate(row, old, -a)
        if row:
            j = min(row)
            a = row[j]
            if j < 8:
                pivots[j] = {k: b/a for k, b in row.items()}
                selected.append(index)
                pivot_values.append(a)
            else:
                assert j == 8
                residuals.append((index, a))
    return pivots, selected, pivot_values, residuals


def specialize_rows(equations, x_value, y_value):
    rows = []
    for polynomial in equations:
        row = {}
        for monomial, coefficient in polynomial.items():
            active = [j for j, exponent in enumerate(monomial[2:]) if exponent]
            assert len(active) <= 1
            if active:
                assert monomial[active[0]+2] == 1
            index = active[0] if active else 8
            value = coefficient*(K.convert(x_value)**monomial[0] if monomial[0] else K.one)
            value *= K.convert(y_value)**monomial[1] if monomial[1] else K.one
            accumulate(row, {index: value}, 1)
        rows.append(row)
    return rows


def affine_solution(rows):
    pivots, selected, values, residuals = row_elimination(rows, K.convert)
    rank = len(pivots)
    record = {'coefficient_rank': rank, 'augmented_rank': rank+bool(residuals),
              'selected_coefficient_rows': selected}
    if residuals:
        record['nonzero_reduced_constant'] = encode_coefficient(residuals[0][1])
        return record, None
    answer = [K.zero]*8
    for j, row in reversed(list(pivots.items())):
        answer[j] = -row.get(8, K.zero)-sum((a*answer[k] for k, a in row.items()
                                           if k < 8 and k != j), K.zero)
    assert all(sum((a*answer[j] for j, a in row.items() if j < 8), K.zero)
               +row.get(8, K.zero) == 0 for row in rows)
    free = [i for i in range(8) if i not in pivots]
    kernels = []
    for free_index in free:
        vector = [K.zero]*8
        vector[free_index] = K.one
        for j, row in reversed(list(pivots.items())):
            vector[j] = -sum((a*vector[k] for k, a in row.items()
                              if k < 8 and k != j), K.zero)
        assert all(sum((a*vector[j] for j, a in row.items() if j < 8), K.zero) == 0
                   for row in rows)
        kernels.append(vector)
    record.update({'particular_z_solution': list(map(encode_coefficient, answer)),
                   'homogeneous_solution_basis': [list(map(encode_coefficient, v)) for v in kernels],
                   'solution_affine_dimension': len(free)})
    return record, answer


def compute():
    q = J.from_B({69: K.one, 72: K.one, 185: K.one, 45: u})
    assert not any(P.linearized(q, q))
    groups = {k: [i for i, weight in enumerate(BWEIGHTS)
                   if character(weight) == (k, 2*k)] for k in [1, 2, 3]}
    image, weight_records, kernels = {}, {}, {}
    for k in [1, 2, 3]:
        indices = groups[k]
        ambient_rank = J.kernel([P.sparse_column(P.B[i]) for i in indices])[0]
        columns = [P.sparse_column(P.linearized(q, P.B[i])) for i in indices]
        jacobi_rank, relations = J.kernel(columns)
        actual_kernel, normal_rows = J.ExactSpan(), []
        for relation in relations:
            row = {indices[i]: a for i, a in relation.items()}
            vector = J.from_B(row)
            if actual_kernel.extend(P.sparse_column(vector), len(normal_rows))[0]:
                normal_rows.append(row)
        assert len(normal_rows) == ambient_rank-jacobi_rank
        kernels[k] = normal_rows
        image[k] = LinearImage(q, indices)
        assert len(image[k].selected) == jacobi_rank
        weight_records[k] = {'character': [k, 2*k], 'ambient_dimension': ambient_rank,
                             'Jacobi_image_dimension': jacobi_rank,
                             'full_Jacobi_kernel_dimension': len(normal_rows),
                             'image_B_indices': image[k].selected}
    assert [len(kernels[k]) for k in [1, 2, 3]] == [16, 8, 0]
    assert [weight_records[k]['Jacobi_image_dimension'] for k in [2, 3]] == [16, 14]
    root_characters = {(J.HA[i]-J.HA[j], J.HB[i]-J.HB[j])
                       for i in range(5) for j in range(5)}
    assert (2, 4) not in root_characters and (3, 6) not in root_characters
    orbit_chi = [P.sparse_column(P.lie_derivative(v, q)) for v, (i, j) in zip(P.vectors, P.labels)
                 if i != j and (J.HA[i]-J.HA[j], J.HB[i]-J.HB[j]) == CHI]
    assert J.kernel(orbit_chi)[0] == 3

    first_rows = [{i: K.convert(a) for i, a in row.items()}
                  for row in J.EXPECTED_INVARIANTS[2:4]]
    for row in first_rows:
        assert all(character(BWEIGHTS[i]) == CHI for i in row)
        assert not any(P.linearized(q, J.from_B(row)))
    assert J.kernel(orbit_chi+[P.sparse_column(J.from_B(row)) for row in first_rows])[0] == 5
    seed1, seed2 = {}, {}
    for variable, row in zip([x, y], first_rows):
        accumulate(seed1, {i: embed(a) for i, a in row.items()}, variable)
    for variable, row in zip(zs, kernels[2]):
        accumulate(seed2, {i: embed(a) for i, a in row.items()}, variable)
    W1 = polynomial_bivector(seed1)
    quadratic = {r: a*embed(K.one/2) for r, a in P.sparse_column(P.linearized(W1, W1)).items()}
    residual2, lift2 = image[2].project_lift(quadratic)
    assert not residual2
    row2 = {i: -a for i, a in lift2.items()}
    accumulate(row2, seed2, 1)
    W2 = polynomial_bivector(row2)
    residual3, lift3 = image[3].project_lift(P.sparse_column(P.linearized(W1, W2)))
    equations = list(residual3.values())
    assert len(equations) == 91 and sum(len(poly) for poly in equations) == 1462
    for poly in equations:
        assert all(m[0]+m[1]+2*sum(m[2:]) == 3 for m in poly)
    encoded_equations = list(map(encode_polynomial, equations))

    # The fixed eight coefficient rows plus any further row give actual 9-minors.
    F, U, V = rational_function_field(('u', 'v'))
    def coefficient_to_F(value):
        value = K.convert(value)
        def polynomial(poly):
            return sum((F(str(a))*U**int(m[0]) for m, a in poly.items()), F(0))
        return polynomial(value.numer)/polynomial(value.denom)
    rows = []
    for poly in equations:
        row = {}
        for monomial, coefficient in poly.items():
            active = [i for i, a in enumerate(monomial[2:]) if a]
            assert len(active) <= 1
            index = active[0] if active else 8
            accumulate(row, {index: coefficient_to_F(coefficient)*V**monomial[1]}, 1)
        rows.append(row)
    pivots, selected, values, residuals = row_elimination(rows, F)
    assert len(pivots) == 8 and len(residuals) == 30
    assert selected == [0, 1, 2, 3, 4, 7, 14, 15]
    det8 = reduce(lambda a, b: a*b, values, F(1))
    minors9 = [det8*value for _, value in residuals]
    # These are polynomials in v; no division at an exceptional direction is used.
    assert all(all(m[1] == 0 for m, a in minor.denom.terms()) for minor in minors9)
    gcd9 = reduce(lambda a, b: a.gcd(b), [minor.numer for minor in minors9])
    expected_gcd = 375*(U-1)*V*(2*V-1)**3*(7*V-1)**3
    assert gcd9 == expected_gcd.numer and expected_gcd.denom == F(1).denom
    assert all(not (minor.numer % gcd9) for minor in minors9)

    directions = []
    for label, xv, yv, expected_rank in [
            ('[1:0]', 1, 0, 8), ('[2:1]', 1, Fraction(1, 2), 8),
            ('[7:1]', 1, Fraction(1, 7), 7), ('[0:1]', 0, 1, 8)]:
        record, solution = affine_solution(specialize_rows(equations, xv, yv))
        assert record['coefficient_rank'] == expected_rank
        assert record['augmented_rank'] == expected_rank+(label == '[0:1]')
        record.update({'direction': label, 'ordinary_third_jet_exists': solution is not None})
        if solution is not None:
            substitutions = [K.convert(xv), K.convert(yv)]+solution
            def evaluate(poly):
                return sum((a*reduce(lambda a, b: a*b,
                                     [value**exponent if exponent else K.one
                                      for value, exponent in zip(substitutions, monomial)],
                                     K.one) for monomial, a in poly.items()), K.zero)
            v1 = J.from_B({i: evaluate(a) for i, a in seed1.items()})
            v2 = J.from_B({i: evaluate(a) for i, a in row2.items()})
            v3 = J.from_B({i: -evaluate(a) for i, a in lift3.items()})
            assert not any(P.linearized(q, v1))
            assert not any(P.badd(P.linearized(q, v2), P.linearized(v1, v1), K.one/2))
            assert not any(P.badd(P.linearized(q, v3), P.linearized(v1, v2)))
            record['full_Jacobi_coefficients_through_ordinary_order_three_verified'] = True
        directions.append(record)

    return {
        'schema_version': 1, 'date': '2026-12-06', 'field': 'Q(u)',
        'base_family': 'P_J(u)=u B45+B69+B72+B185',
        'generic_u_only': True, 'central_character': CHI,
        'full_relative_normal_chi_dimension': 13,
        'unipotent_fixed_central_pencil_dimension': 2,
        'character_spaces': weight_records,
        'first_normal_B_coefficients': [{str(i): encode_coefficient(a) for i, a in row.items()}
                                        for row in first_rows],
        'second_normal_B_coefficients': [{str(i): encode_coefficient(a) for i, a in row.items()}
                                         for row in kernels[2]],
        'quadratic_residual_is_zero': True,
        'third_residual_row_count': len(equations),
        'third_residual_term_count': sum(len(poly) for poly in equations),
        'third_residual_canonical_sha256': digest(encoded_equations),
        'coefficient_serialization_roundtrip_verified': True,
        'chart_x_1': {
            'coefficient_rank_Q_u_v': 8, 'augmented_rank_Q_u_v': 9,
            'selected_eight_rows': selected, 'nonzero_nine_minors_count': len(minors9),
            'additional_rows': [index for index, value in residuals],
            'nine_minor_numerator_gcd': '375*(u-1)*v*(2*v-1)^3*(7*v-1)^3',
            'gcd_in_Q_u_v_up_to_unit': 'v*(2*v-1)^3*(7*v-1)^3',
            'exceptional_pivot_directions_not_discarded': True,
        },
        'direction_checks_over_Q_u': directions,
        'all_ordinary_third_jet_directions_in_central_fixed_pencil': ['[1:0]', '[2:1]', '[7:1]'],
        'allows_arbitrary_other_second_order_normal_characters': True,
        'allows_first_order_parameter_motion': True,
        'infinite_jet_existence_claimed': False,
        'ramified_normal_cone_directions_excluded': False,
        'ramified_counterexample': 'X^3+YZ=0; (X,Y,Z)=(t^2,t^3,-t^3)',
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute()))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: central P_J ordinary third jets exactly at [1:0], [2:1], [7:1]; '
          'full eight second-order directions; infinity obstructed; no ramified-cone exclusion')
