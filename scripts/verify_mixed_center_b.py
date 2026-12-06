#!/usr/bin/env python3
"""The complete PGL5 orbit parameter and tangent strata of the F2 plane.

q(s,t)=B45+B69+s B48+t B123, (s,t)!=0.  Its orbit parameter is t/s.
All 252 ambient Jacobi directions are used.  Gaussian elimination over
Q(t/s), together with exact specializations, proves the rank statement
on the WHOLE parameter line.  The binary-form/flag argument in the
manuscript upgrades the verified stabilizers to a full orbit separation.
This does not classify the local irreducible components at these points.

Requires SymPy and the repository's standard-library verification modules.
Matrix indices in this file and the certificate are zero-based.
"""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

import sympy as S
from sympy.polys.domains import QQ

import polyvectors as P
from verify_bd_components import rational_kernel
from verify_borel_reduction import BWEIGHTS
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_center_b.json'
ABELIAN_ROOTS = [(0, 3), (0, 4), (1, 3), (1, 4)]
ABELIAN_WEDGES = [45, 48, 49, 68, 69, 123]
RADICAL_ROOTS = [(0, 2), (1, 2), (0, 3), (0, 4),
                 (1, 3), (1, 4), (2, 3), (2, 4)]
GAMMA = (1, 1, 0, -1, -1)
RELATIVE_FIXED_INDICES = [126, 127, 143, 105, 106, 52, 53, 73, 27, 28, 23, 24]


def from_B(row):
    out = [{} for _ in P.pairs]
    for i, c in row.items():
        out = P.badd(out, P.B[i], c)
    return out


def pencil(s, t):
    return from_B({45: 1, 69: 1, 48: s, 123: t})


def orbit_columns(q):
    return [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]


def pencil_rank(constant, coefficient, variable):
    """Exact full-column elimination over Q(variable), with one minor.

    The product of the pivot coefficients is the determinant using the
    displayed column order and the displayed (not sorted) row order.
    Zero reductions of every other column give the generic upper bound.
    """
    field = QQ.frac_field(variable)
    x = field.gens[0]
    pivots, rows, indices = {}, [], []
    determinant = field.one
    for i, (a, b) in enumerate(zip(constant, coefficient)):
        column = {r: field.convert(a.get(r, 0))+x*field.convert(b.get(r, 0))
                  for r in a.keys() | b.keys()}
        column = {r: c for r, c in column.items() if c}
        while column:
            row = min(column)
            c = column[row]
            if row not in pivots:
                pivots[row] = {r: v/c for r, v in column.items()}
                determinant *= c
                rows.append(row)
                indices.append(i)
                break
            for r, v in pivots[row].items():
                value = column.get(r, field.zero)-c*v
                if value:
                    column[r] = value
                elif r in column:
                    del column[r]
    coefficient, factors = S.factor_list(determinant.as_expr())
    record = {
        'rank_over_function_field': len(pivots),
        'minor_rows_in_order': rows,
        'minor_columns_in_order': indices,
        'minor_determinant_coefficient': str(coefficient),
        'minor_determinant_factors': [[str(f), int(e)] for f, e in factors],
    }
    return record, determinant.as_expr()


def formal_action(row, left, right):
    """Action on Lambda^2(U tensor Q^*) with ordered basis A,B,C,D."""
    matrix = S.kronecker_product(left, right)
    return {ij: S.factor(sum(c*(matrix[ij[0], ab[0]]*matrix[ij[1], ab[1]]
                                 -matrix[ij[0], ab[1]]*matrix[ij[1], ab[0]])
                              for ab, c in row.items()))
            for ij in combinations(range(4), 2)}


def nonzero_entries(row):
    return {k: v for k, v in row.items() if v}


def root_radical_statistics(roots):
    # Each root E_ij kills a vector iff its j-th coordinate vanishes.
    return {'dimension': len(roots),
            'common_kernel_dimension_in_V': 5-len({j for i, j in roots}),
            'sum_of_images_dimension_in_V': len({i for i, j in roots})}


def relative_normal_form():
    """The 70-dimensional relative normal representation over Q(c).

    This is a generic-parameter statement, not a claim about every
    specialized value of c.  The parameter direction is quotiented out
    BEFORE taking N-invariants; invariants are not an exact functor.
    """
    field = QQ.frac_field('c')
    c = field.gens[0]

    def accumulate(target, source, scalar):
        for i, coefficient in source.items():
            value = target.get(i, field.zero)+scalar*coefficient
            if value:
                target[i] = value
            elif i in target:
                del target[i]

    def kernel(columns):
        pivots, relations = {}, []
        for i, column in enumerate(columns):
            vector = {r: field.convert(v) for r, v in column.items() if v}
            relation = {i: field.one}
            while vector:
                row = min(vector)
                a = vector[row]
                if row not in pivots:
                    pivots[row] = ({r: v/a for r, v in vector.items()},
                                   {j: v/a for j, v in relation.items()})
                    break
                old, old_relation = pivots[row]
                accumulate(vector, old, -a)
                accumulate(relation, old_relation, -a)
            else:
                relations.append(relation)
        return len(pivots), relations

    pivots = {}

    def extend(column, index):
        vector = {r: field.convert(v) for r, v in column.items() if v}
        relation = {index: field.one}
        while vector:
            row = min(vector)
            a = vector[row]
            if row not in pivots:
                pivots[row] = ({r: v/a for r, v in vector.items()},
                               {j: v/a for j, v in relation.items()})
                return True
            old, old_relation = pivots[row]
            accumulate(vector, old, -a)
            accumulate(relation, old_relation, -a)
        return False

    def coordinates(column):
        vector = {r: field.convert(v) for r, v in column.items() if v}
        relation = {}
        for row, (old, old_relation) in sorted(pivots.items()):
            a = vector.get(row, field.zero)
            if a:
                accumulate(vector, old, -a)
                accumulate(relation, old_relation, a)
        assert not vector
        return relation

    q = P.badd(P.B[49], P.B[68], c)
    J = [P.sparse_column(P.linearized(q, b)) for b in P.B]
    tangent_to_family = orbit_columns(q)+[P.sparse_column(q), P.sparse_column(P.B[68])]
    for i, column in enumerate(tangent_to_family):
        extend(column, i)
    assert len(pivots) == 14
    weight_groups = defaultdict(list)
    for i, weight in enumerate(BWEIGHTS):
        weight_groups[weight].append(i)
    normals, normal_B, weights = [], [], []
    jacobi_rank = 0
    for weight, indices in sorted(weight_groups.items()):
        rank, relations = kernel([J[i] for i in indices])
        jacobi_rank += rank
        for relation in relations:
            row = {indices[i]: a for i, a in relation.items()}
            normal = from_B(row)
            if extend(P.sparse_column(normal), 26+len(normals)):
                normals.append(normal)
                normal_B.append(row)
                weights.append(weight)
    assert jacobi_rank == 168 and len(normals) == 70 and len(pivots) == 84
    actions, root_ranks = [], []
    for root in RADICAL_ROOTS:
        action = []
        for normal in normals:
            lift = coordinates(P.sparse_column(P.lie_derivative(P.vf(*root), normal)))
            action.append({i-26: a for i, a in lift.items() if i >= 26})
        actions.append(action)
        root_ranks.append(kernel(action)[0])
    joint = [{(a, j): v for a, action in enumerate(actions)
              for j, v in action[i].items()} for i in range(70)]
    rank, invariant_relations = kernel(joint)
    assert rank == 58 and len(invariant_relations) == 12
    characters = []
    for relation, index in zip(invariant_relations, RELATIVE_FIXED_INDICES):
        row = {}
        for i, a in relation.items():
            accumulate(row, normal_B[i], a)
        assert row == {index: field.one}
        character = tuple(a-b for a, b in zip(BWEIGHTS[index], GAMMA))
        characters.append(character)
        # All twelve are exact compatible linear directions for the family.
        assert not any(P.linearized(P.B[49], P.B[index]))
        assert not any(P.linearized(P.B[68], P.B[index]))
        assert not any(P.linearized(P.B[index], P.B[index]))
    assert len(set(characters)) == 12
    return {
        'field': 'Q(c)', 'generic_parameter_statement': True,
        'Jacobi_rank': jacobi_rank, 'orbit_plus_parameter_dimension': 14,
        'relative_normal_dimension': 70, 'radical_action_ranks': root_ranks,
        'joint_radical_action_rank': rank, 'invariant_dimension': 12,
        'invariant_B_indices': RELATIVE_FIXED_INDICES,
        'invariant_H_stabilizer_torus_characters': characters,
        'normal_B_coefficients': [{str(i): str(a.as_expr()) for i, a in row.items()}
                                  for row in normal_B],
        'normal_weights': weights,
        'each_invariant_is_an_exact_Poisson_linear_lift': True,
        'all_specializations_have_same_fixed_representation': False,
        'capture_of_components_containing_whole_parameter_family':
            'requires manuscript relative-normal-cone and Borel-fixed-point argument',
    }


def compute():
    # Independence and Poisson identities hold in the actual bivector space.
    abelian = [P.B[i] for i in ABELIAN_WEDGES]
    assert rational_kernel([P.sparse_column(v) for v in abelian])[0] == 6
    for u, v in combinations_with_replacement(abelian, 2):
        assert not any(P.linearized(u, v))

    # The supporting cocharacter is nonnegative even on all 276 inputs.
    diagonal, scalar = [-2, -2, -1, 0, 0], 4
    weights = [scalar+sum(a*b for a, b in zip(diagonal, w)) for w in BWEIGHTS]
    assert min(weights) == 0
    assert [i for i, w in enumerate(weights) if not w] == ABELIAN_WEDGES

    # At the chart point X=((0,0),(1,0),(0,1)), a acts with rank four.
    point = (0, 0, 1, 0, 0, 1)
    def value(poly):
        return sum(c*S.prod(x**e for x, e in zip(point, m)) for m, c in poly.items())
    evaluated = S.Matrix([[value(P.vf(*root)[i]) for root in ABELIAN_ROOTS]
                         for i in range(2, 6)])
    assert evaluated.det() == 1
    s, t = S.symbols('s t')
    skew = S.zeros(4)
    coefficients = {(0, 1): 1, (0, 2): s, (1, 3): 1, (2, 3): t}
    for (i, j), c in coefficients.items():
        skew[i, j], skew[j, i] = c, -c
    pfaffian = skew[0, 1]*skew[2, 3]-skew[0, 2]*skew[1, 3]+skew[0, 3]*skew[1, 2]
    assert pfaffian == t-s

    q0 = pencil(1, 0)
    J0 = [P.sparse_column(P.linearized(q0, b)) for b in P.B]
    J1 = [P.sparse_column(P.linearized(P.B[123], b)) for b in P.B]
    jacobi_pencil, determinant = pencil_rank(J0, J1, 'tau')
    tau = S.Symbol('tau')
    assert jacobi_pencil['rank_over_function_field'] == 168
    assert S.expand(determinant+1603087953297408000000000000*tau**65*(tau-1)**17*(tau+1)) == 0

    # The three finite roots of this minor, and the point at infinity.
    special = []
    for label, sv, tv, expected in [('0', 1, 0, 168), ('1', 1, 1, 157),
                                     ('-1', 1, -1, 168), ('infinity', 0, 1, 165)]:
        q = pencil(sv, tv)
        jacobi = exact_rank_certificate([P.sparse_column(P.linearized(q, b)) for b in P.B])
        assert jacobi['rank_Q'] == expected
        orbit = orbit_columns(q)
        gc = exact_rank_certificate(orbit)
        hc = exact_rank_certificate(orbit+[P.sparse_column(q)])
        family = exact_rank_certificate(orbit+[P.sparse_column(q)]+[
            P.sparse_column(P.B[i]) for i in [48, 123]])
        assert gc['rank_Q'] == hc['rank_Q'] == 13
        assert family['rank_Q'] == 14
        special.append({'tau': label, 's': sv, 't': tv, 'Jacobi': jacobi,
                        'tangent_dimension': 252-expected, 'G_orbit': gc,
                        'H_orbit': hc, 'H_plus_fixed_plane': family})

    # Every nonaxis parameter is conjugate to B49+c B68 with c != +/-1.
    c = S.Symbol('c')
    orbit_pencil, orbit_determinant = pencil_rank(orbit_columns(P.B[49]),
                                                 orbit_columns(P.B[68]), 'c')
    assert orbit_pencil['rank_over_function_field'] == 13
    assert S.expand(orbit_determinant-2*(c-1)**11*(c+1)**2) == 0
    for root in RADICAL_ROOTS:
        assert not any(P.lie_derivative(P.vf(*root), P.B[49]))
        assert not any(P.lie_derivative(P.vf(*root), P.B[68]))
    assert BWEIGHTS[49] == BWEIGHTS[68] == GAMMA
    # The commutator algebra recovers a = Hom(V/W,U).
    brackets = set()
    for (i, j), (k, l) in combinations(RADICAL_ROOTS, 2):
        if j == k:
            brackets.add((i, l))
        if l == i:
            brackets.add((k, j))
    assert brackets == set(ABELIAN_ROOTS)

    # Explicit normal forms, verified as identities in the abstract exterior algebra.
    r = S.Symbol('r', nonzero=True)
    hadamard = S.Matrix([[1, 1], [1, -1]])
    left = S.Matrix([[1, 1/r], [1, -1/r]])
    generic = formal_action({(0, 1): 1, (1, 3): 1,
                             (0, 2): -1, (2, 3): -r*r}, left, hadamard)
    assert set(nonzero_entries(generic)) == {(0, 3), (1, 2)}
    assert S.cancel(generic[0, 3]+4*(r-1)/r) == 0
    assert S.cancel(generic[1, 2]-4*(r+1)/r) == 0
    swap = formal_action({(0, 3): 1, (1, 2): c}, S.Matrix([[0, 1], [1, 0]]), S.eye(2))
    assert nonzero_entries(swap) == {(0, 3): -c, (1, 2): -1}
    zero = formal_action({(0, 1): 1, (1, 3): 1, (0, 2): -1}, S.eye(2), hadamard)
    assert nonzero_entries(zero) == {(0, 1): -2, (0, 3): -2, (1, 2): -2}
    infinity = formal_action({(0, 1): 1, (1, 3): 1, (2, 3): -1},
                             hadamard, S.diag(-1, 1))
    assert nonzero_entries(infinity) == {(0, 3): -2, (1, 2): 2, (1, 3): -2}
    normal_form_parameter = (r+1)/(1-r)
    assert S.factor(((normal_form_parameter-1)/(normal_form_parameter+1))**2-r*r) == 0

    axes = []
    for label, row, extra, stats in [
            ('0', {45: 1, 49: 1, 68: 1}, (0, 1), (9, 1, 3)),
            ('infinity', {69: 1, 49: 1, 68: -1}, (3, 4), (9, 2, 4))]:
        q = from_B(row)
        roots = RADICAL_ROOTS+[extra]
        assert all(not any(P.lie_derivative(P.vf(*root), q)) for root in roots)
        rank, kernel = rational_kernel(orbit_columns(q))
        assert rank == 13 and len(kernel) == 11
        diagonal_relations = [v for v in kernel if all(i >= 20 for i in v)]
        assert len(diagonal_relations) == 2
        statistics = root_radical_statistics(roots)
        assert tuple(statistics.values()) == stats
        axes.append({'tau': label, 'normal_form_B_coefficients': row,
                     'radical_roots': roots, 'radical': statistics,
                     'diagonal_Lie_stabilizer': diagonal_relations,
                     'G_orbit_rank_Q': rank})

    return {
        'schema_version': 1, 'date': '2026-12-06', 'field': 'Q and Q(tau)',
        'family': 'B45+B69+s B48+t B123', 'nonzero_parameter_pair_required': True,
        'supporting_cocharacter_diagonal_exponents': diagonal,
        'supporting_cocharacter_scalar_exponent': scalar,
        'zero_weight_ambient_B_indices': ABELIAN_WEDGES,
        'abelian_roots': ABELIAN_ROOTS, 'independent_abelian_wedges': 6,
        'pairwise_Schouten_identities': 21,
        'four_vector_evaluation_point': point, 'four_vector_evaluation_determinant': 1,
        'Poisson_rank_pfaffian': 't-s',
        'Jacobi_pencil': jacobi_pencil, 'specializations': special,
        'normal_form_family': 'B49+c B68',
        'normal_form_parameter_relation': 'tau=((c-1)/(c+1))^2; c!=1,-1',
        'normal_form_G_orbit_pencil': orbit_pencil,
        'normal_form_unipotent_radical': root_radical_statistics(RADICAL_ROOTS),
        'normal_form_radical_roots': RADICAL_ROOTS,
        'normal_form_diagonal_stabilizer_character': GAMMA,
        'normal_form_commutator_roots': sorted(brackets),
        'axis_normal_forms_and_stabilizers': axes,
        'full_orbit_separation': 'requires manuscript intrinsic-flag and discriminant-ratio proof',
        'orbit_parameter': '[s:t]', 'all_nonzero_G_orbit_dimensions': 13,
        'all_nonzero_H_orbit_dimensions': 13,
        'H_saturation_of_fixed_plane_dimension': 14,
        'tangent_strata': {'tau=1': 95, 'tau=infinity': 87, 'otherwise': 84},
        'Poisson_rank_strata': {'tau=1': 2, 'otherwise': 4},
        'generic_relative_normal_representation': relative_normal_form(),
        'local_irreducible_components_classified': False,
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
    print('PASS: F2 orbits parameterized by P1; full tangent dimensions '
          '95 at 1, 87 at infinity, 84 elsewhere; G/H orbits 13 throughout; '
          'generic relative normal 70 has twelve projective fixed points')
