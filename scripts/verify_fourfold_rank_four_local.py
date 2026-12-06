#!/usr/bin/env python3
"""An exact 22-variable model of the full Pfaffian-open fourfold locus.

Starting from the complete 31-variable Jacobi ideal, this verifies nine
eliminations whose only denominators are powers of c=y19=Pf(pi)(0).
The 22-variable ideal is specified by substitution in all original
generators, not by a Taylor truncation.  Its large expansion and minimal
prime decomposition are deliberately not performed here.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path
import json

import sympy as S
import verify_fourfold_residual as R

F, L, G, Q = R.F, R.L, R.G, R.Q
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'fourfold_rank_four_local.json'
CONSTANT = [19, 21, 22, 30]
CUBIC = [6, 7]


def encode(row):
    return [[i, list(m), str(a)] for (i, m), a in sorted(row.items())]


def uniform_cubic_left_inverse(polynomials, row_weights, weights):
    """Polynomial combinations yield c^2*y6 and c*y7 at highest degree."""
    def monomials(total):
        if total < 0:
            return []
        result = []
        ranges = [range(total//weights[i]+1) for i in CONSTANT]
        for exponents in product(*ranges):
            if sum(e*weights[i] for i, e in zip(CONSTANT, exponents)) == total:
                result.append(tuple(i for i, e in zip(CONSTANT, exponents)
                                    for _ in range(e)))
        return result

    result = []
    for target, power in [(6, 2), (7, 1)]:
        total = weights[target]+4*power
        candidates = []
        for j, (row, weight) in enumerate(zip(polynomials, row_weights)):
            for multiplier in monomials(total-weight):
                column = {(i, tuple(sorted(m+multiplier))): a
                          for (i, m), a in row.items()}
                candidates.append((j, multiplier, column))
        span = L.Span()
        for j, multiplier, column in sorted(candidates, key=lambda item:
                (len(item[2]), sum(len(str(a)) for a in item[2].values()),
                 item[0], item[1])):
            span.add(column, (j, multiplier))
        remainder, witness = span.solve({(target, (19,)*power): Q(1)})
        assert not remainder
        check = {}
        for (j, multiplier), coefficient in witness.items():
            for (i, m), a in polynomials[j].items():
                L.accumulate(check, {(i, tuple(sorted(m+multiplier))): a*coefficient}, 1)
        assert check == {(target, (19,)*power): Q(1)}
        result.append({'target': target, 'Pfaffian_power': power,
                       'coefficient_identity': encode(witness)})
    return result


def compute():
    basis, span, fields = F.model()
    _, weights_original = G.action_data(basis, span, fields)
    jacobi = L.reduced_rows(F.coefficient_equations(basis))
    summary, ideal, substitutions = R.finite_model(basis, weights_original, jacobi)
    assert len(ideal) == 105 and summary['generator_term_count'] == 123693
    degrees_original = [max(sum(m) for row in b for m in row) for b in basis]
    degree = [degrees_original[i] for i in summary['free_Euler_indices']]
    assert all(all(sum(degree[j] for j in monomial) == degrees_original[i]
                   for monomial in row) for i, row in substitutions.items())
    weights = summary['parameter_weights']
    groups = {}
    for j, row in enumerate(ideal):
        ds = set(sum(degree[i] for i in m) for m in row)
        assert len(ds) == 1
        groups.setdefault(ds.pop(), []).append((j, row))
    assert {d: len(rows) for d, rows in groups.items()} == {1:1, 2:7, 3:20, 4:39, 5:30, 6:8}
    assert [i for i, d in enumerate(degree) if d == 0] == CONSTANT
    assert [i for i, d in enumerate(degree) if d == 3] == CUBIC

    c, p, q, r = S.symbols('c p q r')
    constant_variables = dict(zip(CONSTANT, [c, p, q, r]))
    y = S.symbols('y0:31')
    def expression(row, variables):
        return S.Add(*[S.Rational(str(a))*S.prod(variables[i] for i in m)
                       for m, a in row.items()])

    # The sole degree-one equation has coefficient c on y1.
    first = expression(groups[1][0][1], dict(enumerate(y)))
    assert S.diff(first, y[1]) == y[19]
    assert S.diff(first, y[1], 2) == 0

    quadratic = [i for i, d in enumerate(degree) if d == 2]
    assert quadratic == [0, 3, 4, 8, 9, 10, 13, 14, 15, 23, 24, 26]
    matrix = []
    for _, row in groups[2]:
        entries = []
        for i in quadratic:
            coefficient = {}
            for m, a in row.items():
                if i in m:
                    assert m.count(i) == 1
                    rest = tuple(j for j in m if j != i)
                    assert set(rest) <= set(CONSTANT)
                    L.accumulate(coefficient, {rest:a}, 1)
            entries.append(expression(coefficient, constant_variables))
        matrix.append(entries)
    matrix = S.Matrix(matrix)
    assert matrix.shape == (7,12)

    # A triangular coordinate change removes all spurious minor factors.
    # The new coordinates y13 and y24 below mean k and V respectively.
    delta = p-r
    coordinate_expressions = {i:y[i] for i in quadratic}
    coordinate_expressions[24] = y[24]-5*y[14]
    coordinate_expressions[13] = (y[13]-(4*r+S.Rational(13,2)*delta-q*q/c)*y[8]
        -(3*r+S.Rational(13,2)*delta-q*q/c)*y[14]
        -p*(y[24]-5*y[14])+q*delta/c*(y[9]+y[15]))
    change = S.Matrix([[S.diff(coordinate_expressions[i],y[j])
                        for j in quadratic] for i in quadratic])
    assert S.factor(change.det()) == 1
    transformed = matrix*change
    transformed = transformed.applyfunc(S.cancel)
    # Replace row3 by row3+4*row5, an invertible row operation.
    transformed[3,:] = transformed[3,:]+4*transformed[5,:]
    row_operation = S.eye(7)
    row_operation[3,:] = row_operation[3,:]+4*row_operation[5,:]
    pivot_data = [(3,23,12*c), (4,3,-2*c), (5,10,-6*c),
                  (1,24,2*c), (2,4,-6*c), (0,0,18*c)]
    reduced = transformed.copy()
    for row, variable, expected in pivot_data:
        column = quadratic.index(variable)
        pivot = S.cancel(reduced[row,column])
        assert S.expand(pivot-expected) == 0
        reduced[row,:] = reduced[row,:]/pivot
        row_operation[row,:] = row_operation[row,:]/pivot
        for other in range(7):
            if other != row:
                coefficient = reduced[other,column]
                reduced[other,:] = reduced[other,:]-coefficient*reduced[row,:]
                row_operation[other,:] = row_operation[other,:]-coefficient*row_operation[row,:]
        reduced = reduced.applyfunc(S.cancel)
        row_operation = row_operation.applyfunc(S.cancel)
    assert all(S.cancel(a)==0 for a in reduced-row_operation*matrix*change)
    assert all(a == 0 for a in reduced[6,:])
    # Each remaining coefficient has denominator a scalar times c^k.
    for value in reduced:
        denominator = S.denom(S.cancel(value))
        assert denominator.free_symbols <= {c}
        assert S.Poly(denominator,c).length() <= 1

    cubic_rows, cubic_weights = [], []
    for _, row in groups[3]:
        polynomial = {}
        for m, a in row.items():
            hits = [i for i in CUBIC if i in m]
            if hits:
                assert len(hits) == 1
                variable = hits[0]
                rest = list(m); rest.remove(variable)
                assert set(rest) <= set(CONSTANT)
                polynomial[variable, tuple(rest)] = a
        cubic_rows.append(polynomial)
        cubic_weights.append(sum(weights[i] for i in next(iter(row))))
    left_inverse = uniform_cubic_left_inverse(cubic_rows, cubic_weights, weights)

    eliminated = [1]+[variable for _,variable,_ in pivot_data]+CUBIC
    retained = [i for i in range(31) if i not in eliminated]
    assert len(retained) == 22
    assert Counter(degree[i] for i in retained) == {0:4, 1:12, 2:6}
    return {
        'date':'2026-12-07', 'version':'v0.19', 'field':'Q, localized at c=y19',
        'source_generators_sha256':summary['generators_sha256'],
        'source_generator_count':len(ideal),
        'Jacobi_groups_by_spatial_coefficient_degree_plus_one':
            [[d,[j for j,_ in groups[d]]] for d in sorted(groups)],
        'constant_variables':{'19':'c=Pf(pi)(0)','21':'p','22':'q','30':'r'},
        'degree_one_equation':str(first),
        'quadratic_variables':quadratic,
        'quadratic_coordinate_change':{str(i):str(coordinate_expressions[i]) for i in [13,24]},
        'coordinate_change_determinant':'1',
        'quadratic_row_operation':'row3 <- row3+4*row5',
        'quadratic_unit_pivots':[[row,i,str(value)] for row,i,value in pivot_data],
        'quadratic_final_coefficient_matrix':[[str(a) for a in row] for row in reduced.tolist()],
        'quadratic_row_operations_matrix':[[str(a) for a in row] for row in row_operation.tolist()],
        'cubic_left_inverse':left_inverse,
        'eliminated_variable_indices_in_order':eliminated,
        'retained_variable_indices':retained,
        'retained_spatial_degrees':[[d,[i for i in retained if degree[i]==d]] for d in range(3)],
        'full_model_definition':'Substitute the nine exact elimination rules in every one of the original 105 generators over Q[c,c^-1].',
        'full_model_isomorphism':True,
        'expanded_22_variable_ideal_computed':False,
        'minimal_prime_decomposition_computed':False,
    }


if __name__ == '__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: exact full Pfaffian-open reduction from 31 to 22 variables; only Pfaffian denominators.')
