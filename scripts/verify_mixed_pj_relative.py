#!/usr/bin/env python3
"""Generic relative normal representation of P_J(u).

Over Q(u), the orbit and parameter span 16 directions.  The remaining
56-dimensional Jacobi tangent representation has nine invariants under
the eight-dimensional unipotent stabilizer, with torus multiplicities
2,2,5.  Two boundary cocharacters give actual linear Poisson slices.
The middle character has no nonzero nonnegative supporting cocharacter,
and its quadratic obstruction vanishes; higher directions remain open.
An interior cocharacter makes the whole 236-dimensional relative source
positive.  Its 180 image variables can be eliminated polynomially, leaving
all 56 normal variables with equation degree at most 18.  This verifier
certifies the weights and graded ranks, not an expansion of that ideal.

Requires SymPy.  This is a generic-parameter statement: the data do not
assert unchanged representations at all specialized parameters.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import json

from sympy.polys.domains import QQ

import polyvectors as P
from verify_borel_reduction import BWEIGHTS
from verify_bd_components import rational_kernel

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_pj_relative.json'
K = QQ.frac_field('u')
u = K.gens[0]
HA = (0, -1, 0, 1, 0)
HB = (-2, 1, -2, 0, 3)
NILPOTENT_MATRICES = [
    {(0, 1): 1}, {(0, 3): 1}, {(0, 4): 1}, {(1, 3): 1},
    {(1, 4): 1}, {(2, 3): 1}, {(2, 4): 1}, {(3, 4): 1, (2, 1): 1},
]
A3_INDICES = [45, 48, 49, 52, 53, 68, 69, 72, 73, 123, 126, 127, 142, 143, 185]
N24_ZERO_INDICES = [2, 10, 45, 53, 69, 71, 72, 77, 143, 172, 185, 201]
EXPECTED_INVARIANTS = [
    {49: K.one}, {52: K.one},
    {84: K.one, 32: -2, 24: 4, 1: -4, 51: -2, 9: 1, 83: -1, 6: -1},
    {207: K.one, 24: -u-8, 70: 5, 206: 1, 141: 3, 57: -4*u-2,
     1: 5*u+8, 51: 4, 6: -2*u, 9: -2, 85: 2*u-1, 158: 2,
     32: 2-2*u, 147: 2},
    {2: K.one}, {10: K.one}, {71: K.one}, {77: K.one}, {201: K.one},
]


def accumulate(target, source, scalar):
    for i, coefficient in source.items():
        value = target.get(i, K.zero)+scalar*coefficient
        if value:
            target[i] = value
        elif i in target:
            del target[i]


class ExactSpan:
    def __init__(self):
        self.pivots = {}

    def extend(self, column, index):
        vector = {r: K.convert(c) for r, c in column.items() if c}
        relation = {index: K.one}
        while vector:
            row = min(vector)
            a = vector[row]
            if row not in self.pivots:
                self.pivots[row] = (
                    {r: c/a for r, c in vector.items()},
                    {i: c/a for i, c in relation.items()})
                return True, None
            old, old_relation = self.pivots[row]
            accumulate(vector, old, -a)
            accumulate(relation, old_relation, -a)
        return False, relation

    def coordinates(self, column):
        vector = {r: K.convert(c) for r, c in column.items() if c}
        relation = {}
        for row, (old, old_relation) in sorted(self.pivots.items()):
            a = vector.get(row, K.zero)
            if a:
                accumulate(vector, old, -a)
                accumulate(relation, old_relation, a)
        return vector, relation

    def __len__(self):
        return len(self.pivots)


def kernel(columns):
    span, relations = ExactSpan(), []
    for i, column in enumerate(columns):
        independent, relation = span.extend(column, i)
        if not independent:
            relations.append(relation)
    return len(span), relations


def from_B(row):
    out = [{} for _ in P.pairs]
    for i, c in row.items():
        out = P.badd(out, P.B[int(i)], c)
    return out


def from_matrix(row):
    out = [{} for _ in range(6)]
    for ij, c in row.items():
        out = [P.add(a, b, c) for a, b in zip(out, P.vf(*ij))]
    return out


def matrix_bracket(a, b):
    out = {}
    for (i, j), c in a.items():
        for (k, l), d in b.items():
            if j == k:
                out[i, l] = out.get((i, l), 0)+c*d
            if l == i:
                out[k, j] = out.get((k, j), 0)-c*d
    return {ij: c for ij, c in out.items() if c}


def encode(row):
    return {str(i): str(K.convert(c).as_expr()) for i, c in row.items()}


def positive_relative_model(q, tangent_to_family, characters, jacobi):
    """All relative directions are positive after removing T_Y.

    This records the finite full relative problem, without expanding its
    56-variable ideal.  In particular it does not retain only the nine
    unipotent-fixed normal directions or only the central pencil.
    """
    h=(0,1,0,2,3)
    weights=[sum(a*b for a,b in zip(h,w))+5 for w in BWEIGHTS]
    groups=defaultdict(list)
    for i,w in enumerate(weights):groups[w].append(i)
    dimensions={w:rational_kernel([P.sparse_column(P.B[i]) for i in ids])[0]
                for w,ids in sorted(groups.items())}
    assert dimensions=={-1:1,0:6,1:11,2:22,3:29,4:38,5:38,
                       6:38,7:29,8:22,9:11,10:6,11:1}
    assert groups[-1]==[73] and groups[0]==[45,53,69,72,143,185]
    assert all(weights[i]==0 for i in (45,69,72,185))
    diagonal=from_matrix({(i,i):c for i,c in enumerate(h) if c})
    assert P.lie_derivative(diagonal,q)==from_B({45:5*u,69:5,72:5,185:5})

    family_groups=defaultdict(list)
    for (i,j),column in zip(P.labels,tangent_to_family[:24]):
        family_groups[h[i]-h[j]].append(column)
    family_groups[0].extend(tangent_to_family[24:])
    family_dimensions={w:kernel(columns)[0]
                       for w,columns in sorted(family_groups.items())}
    family_dimensions={w:n for w,n in family_dimensions.items() if n}
    assert family_dimensions=={-1:1,0:6,1:4,2:3,3:2}

    span=ExactSpan()
    for i,column in enumerate(tangent_to_family):span.extend(column,i)
    assert len(span)==16
    source=[]
    for i in sorted(range(276),key=lambda i:(weights[i],i)):
        if span.extend(P.sparse_column(P.B[i]),26+len(source))[0]:source.append(i)
    assert len(source)==236 and len(span)==252
    assert min(weights[i] for i in source)>0
    normal_weights=[(4*a+3*b)//5 for a,b in characters]
    assert all((4*a+3*b)%5==0 for a,b in characters)
    normal_counts=Counter(normal_weights)
    assert normal_counts=={1:7,2:16,3:17,4:15,5:1}
    source_counts=Counter(weights[i] for i in source)
    image_counts={w:kernel([jacobi[i] for i in source if weights[i]==w])[0]
                  for w in sorted(source_counts)}
    assert {w:source_counts[w]-image_counts[w] for w in source_counts
            if source_counts[w]>image_counts[w]}==dict(normal_counts)
    assert sum(image_counts.values())==180
    root_weights=sorted((h[i]-h[j] for i,j in P.labels),reverse=True)
    target_bound=sum(root_weights[:3])+10
    assert root_weights[:3]==[3,3,2] and target_bound==18
    return {'cocharacter_GL':h,'cocharacter_scalar':5,
            'torus_character_weight':'(4*a+3*b)/5',
            'ambient_weight_dimensions':dimensions,
            'family_tangent_weight_dimensions':family_dimensions,
            'nonpositive_ambient_equals_nonpositive_family_tangent':True,
            'full_relative_source_B':source,'full_relative_source_dimension':236,
            'full_relative_source_weight_dimensions':dict(sorted(source_counts.items())),
            'full_relative_image_weight_dimensions':image_counts,
            'full_relative_normal_weight_dimensions':dict(sorted(normal_counts.items())),
            'all_relative_source_weights_positive':True,
            'full_relative_normal_dimension':56,
            'polynomial_image_correction_degree_bound':11,
            'full_relative_equation_degree_bound':target_bound,
            'all_normal_directions_retained':True,
            'full_relative_ideal_expanded_or_decomposed':False}


def compute():
    q = from_B({69: K.one, 72: K.one, 185: K.one, 45: u})
    assert not any(P.linearized(q, q))
    for row in NILPOTENT_MATRICES:
        assert not any(P.lie_derivative(from_matrix(row), q))
    for h, scalar in [(HA, 1), (HB, 7)]:
        F = from_matrix({(i, i): c for i, c in enumerate(h) if c})
        assert P.lie_derivative(F, q) == from_B({69: scalar, 72: scalar, 185: scalar, 45: scalar*u})
    # All eight matrices are strictly upper triangular in this ordering.
    order = {i: j for j, i in enumerate([0, 2, 1, 3, 4])}
    assert all(order[i] < order[j] for row in NILPOTENT_MATRICES for i, j in row)
    nspan = ExactSpan()
    for i, row in enumerate(NILPOTENT_MATRICES):
        assert nspan.extend(row, i)[0]
    for a, b in combinations_with_replacement(NILPOTENT_MATRICES, 2):
        assert not nspan.coordinates(matrix_bracket(a, b))[0]
    for h in [HA, HB]:
        for row in NILPOTENT_MATRICES:
            assert len({h[i]-h[j] for i, j in row}) == 1

    J = [P.sparse_column(P.linearized(q, b)) for b in P.B]
    tangent_to_orbit = [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]
    tangent_to_orbit.append(P.sparse_column(q))
    assert kernel(tangent_to_orbit)[0] == 15
    tangent_to_family = tangent_to_orbit+[P.sparse_column(P.B[45])]
    tangent_span = ExactSpan()
    for i, column in enumerate(tangent_to_family):
        tangent_span.extend(column, i)
    assert len(tangent_span) == 16
    groups = defaultdict(list)
    for i, w in enumerate(BWEIGHTS):
        character = (sum(a*b for a, b in zip(w, HA))+1,
                     sum(a*b for a, b in zip(w, HB))+7)
        groups[character].append(i)
    normal_B, normals, characters = [], [], []
    jacobi_rank = 0
    for character, indices in sorted(groups.items()):
        rank, relations = kernel([J[i] for i in indices])
        jacobi_rank += rank
        for relation in relations:
            row = {indices[i]: c for i, c in relation.items()}
            normal = from_B(row)
            if tangent_span.extend(P.sparse_column(normal), 26+len(normals))[0]:
                normal_B.append(row)
                normals.append(normal)
                characters.append(character)
    assert jacobi_rank == 180 and len(normals) == 56 and len(tangent_span) == 72
    actions, action_ranks = [], []
    for row in NILPOTENT_MATRICES:
        action = []
        for normal in normals:
            residual, lift = tangent_span.coordinates(
                P.sparse_column(P.lie_derivative(from_matrix(row), normal)))
            assert not residual
            action.append({i-26: c for i, c in lift.items() if i >= 26})
        actions.append(action)
        action_ranks.append(kernel(action)[0])
    joint = [{(a, j): c for a, action in enumerate(actions)
              for j, c in action[i].items()} for i in range(56)]
    joint_rank, invariant_relations = kernel(joint)
    assert joint_rank == 47 and len(invariant_relations) == 9
    invariants, invariant_characters = [], []
    for relation in invariant_relations:
        row = {}
        for i, c in relation.items():
            accumulate(row, normal_B[i], c)
        invariant_weights = {characters[i] for i in relation}
        assert len(invariant_weights) == 1
        invariants.append(row)
        invariant_characters.append(next(iter(invariant_weights)))
    assert invariants == EXPECTED_INVARIANTS
    assert invariant_characters == [(-1, 3)]*2+[(1, 2)]*2+[(2, -1)]*5

    # A positive character cone with rays (3,1) and (1,2).
    weight_counts = Counter(characters)
    assert sorted(weight_counts.items()) == [
        ((-2, 6), 3), ((-1, 3), 2), ((-1, 8), 7), ((0, 5), 15),
        ((1, 2), 13), ((1, 7), 1), ((2, -1), 5), ((2, 4), 8), ((3, 1), 2)]
    for a, b in [(3, 1), (1, 2)]:
        assert all(a*x+b*y >= 0 for x, y in characters)
        assert sum(n for (x, y), n in weight_counts.items() if a*x+b*y == 0) == 5
    # Every other inequality follows from the two extreme ones.
    for x, y in weight_counts:
        # (x,y)=A*(-1,3)+B*(2,-1), A=(x+2y)/5, B=(3x+y)/5.
        assert x+2*y >= 0 and 3*x+y >= 0
    # (1,2)=(-1,3)+(2,-1); a nonnegative cocharacter can vanish
    # on this middle character only when it vanishes on both extremes.
    assert (1, 2) == tuple(a+b for a, b in zip((-1, 3), (2, -1)))

    # The two edge invariant subspaces have exact compatible linear lifts.
    for indices in [[49, 52], [2, 10, 71, 77, 201]]:
        for i, j in combinations_with_replacement(indices, 2):
            assert not any(P.linearized(P.B[i], P.B[j]))
    # The middle pencil has zero quadratic obstruction, but we do not
    # infer an actual lift or eliminate higher normal coordinates from it.
    image = ExactSpan()
    for i in groups[(2, 4)]:
        image.extend(J[i], i)
    assert len(image) == 16
    for a, b in combinations_with_replacement([from_B(invariants[2]), from_B(invariants[3])], 2):
        assert not image.coordinates(P.sparse_column(P.linearized(a, b)))[0]

    h_left, h_right = (-2, -2, -2, 3, 3), (-4, 1, -4, 1, 6)
    left_groups, right_groups = defaultdict(list), defaultdict(list)
    for i, w in enumerate(BWEIGHTS):
        left_groups[sum(a*b for a, b in zip(h_left, w))+10].append(i)
        right_groups[sum(a*b for a, b in zip(h_right, w))+15].append(i)
    assert min(left_groups) == 0 and left_groups[0] == A3_INDICES
    assert min(right_groups) == -5 and right_groups[-5] == [73]
    assert right_groups[0] == N24_ZERO_INDICES
    for indices in [A3_INDICES, N24_ZERO_INDICES+[73]]:
        assert rational_kernel([P.sparse_column(P.B[i]) for i in indices])[0] == len(indices)
        for i, j in combinations_with_replacement(indices, 2):
            assert not any(P.linearized(P.B[i], P.B[j]))
    # The differential of the actual exp(t E45) action is minus this Lie
    # derivative, so it is -B73 and is transverse to the hyperplane slice.
    assert P.lie_derivative(P.vf(3, 4), q) == P.B[73]
    q2 = from_B({69: 1, 72: 1, 185: 1, 45: 2})
    orbits2 = [P.sparse_column(P.lie_derivative(v, q2)) for v in P.vectors]
    assert rational_kernel(orbits2+[P.sparse_column(P.B[i]) for i in A3_INDICES])[0] == 21
    dimensions = {}
    for name, groups0 in [('A3', left_groups), ('N24', right_groups)]:
        dimensions[name] = {str(d): rational_kernel(
            [P.sparse_column(P.B[i]) for i in indices])[0] for d, indices in sorted(groups0.items())}
    finite_model=positive_relative_model(q,tangent_to_family,characters,J)
    return {
        'schema_version': 1, 'field': 'Q(u)', 'generic_parameter_only': True,
        'family_B_coefficients': {'45': 'u', '69': '1', '72': '1', '185': '1'},
        'H_stabilizer_torus_cocharacters': [HA, HB],
        'H_stabilizer_torus_scalar_exponents': [1, 7],
        'unipotent_stabilizer_matrices': [[[i, j, c] for (i, j), c in row.items()]
                                           for row in NILPOTENT_MATRICES],
        'H_orbit_dimension': 15, 'orbit_plus_parameter_dimension': 16,
        'Jacobi_rank': 180, 'relative_normal_dimension': 56,
        'normal_B_coefficients': list(map(encode, normal_B)),
        'normal_characters': characters,
        'unipotent_action_matrices': [[encode(row) for row in action] for action in actions],
        'unipotent_action_ranks': action_ranks,
        'joint_action_rank': 47,
        'invariant_B_coefficients': list(map(encode, invariants)),
        'invariant_characters': invariant_characters,
        'projective_fixed_locus_dimensions': [1, 1, 4],
        'normal_weight_multiplicities': [[list(w), n] for w, n in sorted(weight_counts.items())],
        'nonnegative_cocharacter_extreme_rays': [[3, 1], [1, 2]],
        'middle_quadratic_obstruction_is_zero': True,
        'middle_character_has_nonzero_nonnegative_support': False,
        'ambient_weight_dimensions': dimensions,
        'left_fixed_B_indices': A3_INDICES,
        'right_negative_B_indices': [73], 'right_fixed_B_indices': N24_ZERO_INDICES,
        'right_negative_direction_is_transverse_group_direction': True,
        'orbit_plus_abelian_fixed_space_rank_at_u_2': 21,
        'capture_statement_scope': 'components containing the closure of H P_J(A1)',
        'all_special_parameter_components_captured_by_this_relative_calculation': False,
        'full_positive_relative_model':finite_model,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute()))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, separators=(',', ':'))+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: P_J generic relative normal 56; nine unipotent invariants; '
          'fixed P1 + P1 + P4; two exact nonnegative fixed slices; '
          'middle quadratic obstruction zero; full positive relative source 236; '
          '56-variable ideal degree bound 18')
