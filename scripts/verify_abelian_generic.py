#!/usr/bin/env python3
"""Normal forms, rank criteria and relative tangent spaces of A_2 and A_3.

The 3-parameter normal form and its finite signed-permutation ambiguity
and the invertible Jordan strata are proved in the manuscript by
orthogonal linear algebra and intrinsic flag recovery. This verifier
checks its polynomial identities, orbit/family dimensions, and the exact
graded Jacobi ranks used to determine the GENERIC relative tangent spaces.
It does not expand or decompose the resulting full degree-at-most-7 ideals.
"""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

import sympy as S
import polyvectors as P
from verify_bd_components import rational_kernel, numeric_rank_witness
from verify_pure_twenty import exact_rank_certificate

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'abelian_generic.json'
SAMPLE = (2, 3, 5)


def normal_form(kind):
    # v_(i,a) is e_i tensor f_a, ordered i=0,1,2 and a=0,1.
    roots = ([(i+2, a) for i in range(3) for a in range(2)] if kind == 3
             else [(a, i+2) for i in range(3) for a in range(2)])
    v = [P.vf(*ij) for ij in roots]
    zero = lambda: [{} for _ in P.pairs]
    q0 = zero()
    for i, c in enumerate((-1, 1, 1)):
        q0 = P.badd(q0, P.wedge(v[2*i], v[2*i+1]), c)
    d1 = P.badd(P.wedge(v[2], v[4]), P.wedge(v[3], v[5]))
    d2 = P.badd(P.wedge(v[4], v[0]), P.wedge(v[5], v[1]), -1)
    d3 = P.badd(P.wedge(v[0], v[3]), P.wedge(v[1], v[2]))
    return roots, [P.wedge(a, b) for a, b in combinations(v, 2)], [q0, d1, d2, d3]


def normalized_carrier_identities():
    """All nine alpha coefficients, including repeated/nonsemisimple types."""
    A = S.Matrix(3, 3, S.symbols('a0:9'))
    J = S.diag(1, -1, -1)
    K = A*J*A.T*J
    r = S.zeros(6)

    def add(i, j, c):
        r[i, j] += c
        r[j, i] -= c

    for i, c in enumerate((-1, 1, 1)):
        add(2*i, 2*i+1, c)
    for k, (i, j) in enumerate(((1, 2), (2, 0), (0, 1))):
        add(2*i, 2*j, A[k, 0]+A[k, 1])
        add(2*i+1, 2*j+1, A[k, 0]-A[k, 1])
        add(2*i, 2*j+1, A[k, 2])
        add(2*i+1, 2*j, A[k, 2])
    pf = S.expand(P.pfaffian(r.tolist()))
    assert S.expand(pf-S.trace(K)-2*A.det()+1) == 0
    cofactors = S.zeros(6)
    for i, j in combinations(range(6), 2):
        rest = [k for k in range(6) if k not in (i, j)]
        value = (-1)**(i+j+1)*P.pfaffian(r.extract(rest, rest).tolist())
        cofactors[i, j] = value
        cofactors[j, i] = -value
    gamma = S.Matrix(3, 3, lambda i, j:
                     S.expand((cofactors[2*i, 2*j+1]+cofactors[2*j, 2*i+1])/2))
    assert (gamma-J+A*J*A.T).applyfunc(S.expand) == S.zeros(3)
    return {'Pfaffian': 'tr(A*J*A.T*J)+2*det(A)-1',
            'fourth_exterior_symmetric_component': 'J-A*J*A.T',
            'all_nine_alpha_parameters_checked': True,
            'J': [1, -1, -1]}


def compute():
    all_matrix_identities = normalized_carrier_identities()
    source = [P.sparse_column(b) for b in P.B]
    rank, selected, _ = P.rank_columns(source, keep_certificate=True)
    assert rank == 252
    basis = [P.B[i] for i in selected]
    assert rational_kernel([P.sparse_column(b) for b in basis])[0] == 252
    degree_groups = defaultdict(list)
    for i, b in enumerate(basis):
        degrees = {sum(m) for p in b for m in p}
        assert len(degrees) == 1
        degree_groups[next(iter(degrees))].append(i)
    assert {d: len(ii) for d, ii in degree_groups.items()} == {0:15, 1:66, 2:90, 3:66, 4:15}

    # The universal six-dimensional carrier matrix; this is the chart matrix
    # for A_3, but its Pfaffian is not the Poisson rank criterion for A_2.
    a, b, c = S.symbols('a b c')
    matrix = S.zeros(6)
    for i, j, coefficient in [(0,1,-1), (2,3,1), (4,5,1), (2,4,a),
                               (3,5,a), (4,0,b), (5,1,-b), (0,3,c), (1,2,c)]:
        matrix[i,j] += coefficient
        matrix[j,i] -= coefficient
    pf = S.expand(P.pfaffian(matrix.tolist()))
    assert pf == a*a+b*b+c*c+2*a*b*c-1
    assert S.expand(matrix.det()-pf**2) == 0

    records = {}
    for kind in (2, 3):
        roots, family, normal = normal_form(kind)
        assert all(j != k and ell != i for (i,j), (k,ell) in combinations(roots,2))
        assert rational_kernel([P.sparse_column(v) for v in family])[0] == 15
        for x, y in combinations_with_replacement(family,2):
            assert not any(P.linearized(x,y))
        q = normal[0]
        for coefficient, direction in zip(SAMPLE,normal[1:]):
            q = P.badd(q,direction,coefficient)
        assert not any(P.linearized(q,q))
        jacobi = [P.sparse_column(P.linearized(q,v)) for v in basis]
        by_weight = {}
        for degree, indices in sorted(degree_groups.items()):
            weight = degree if kind == 3 else 4-degree
            rank_data = exact_rank_certificate([jacobi[i] for i in indices])
            by_weight[weight] = {'source_dimension':len(indices),
                                'Jacobi_rank':rank_data,
                                'kernel_dimension':len(indices)-rank_data['rank_Q']}
        expected_kernels = [15, 50 if kind==2 else 46, 0, 0, 0]
        assert [by_weight[w]['kernel_dimension'] for w in range(5)] == expected_kernels
        orbit = [P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]
        g, h = exact_rank_certificate(orbit), exact_rank_certificate(orbit+[P.sparse_column(q)])
        saturation = exact_rank_certificate(orbit+[P.sparse_column(v) for v in normal[1:]])
        assert [g['rank_Q'],h['rank_Q'],saturation['rank_Q']] == [18,18,21]
        orbit_groups = defaultdict(list)
        for column in orbit:
            if not column:
                continue
            degrees = {sum(m) for _, m in column}
            assert len(degrees) == 1
            degree = next(iter(degrees))
            weight = degree if kind==3 else 4-degree
            orbit_groups[weight].append(column)
        orbit_weights = {w:rational_kernel(columns)[0]
                         for w,columns in orbit_groups.items()}
        assert orbit_weights == {0:12,1:6}

        # A uniform upper bound on the rank in weight 1.  For A_2 this
        # target has dimension 16, while for A_3 it has dimension 20.
        first_degree = 3 if kind==2 else 1
        images = [P.sparse_column(P.linearized(x,basis[j]))
                  for x in family for j in degree_groups[first_degree]]
        target_rank = exact_rank_certificate(images)
        assert target_rank['rank_Q'] == (16 if kind==2 else 20)
        # All highest-weight bivectors arise from a commuting opposite
        # radical. Their mutual bracket is zero, eliminating weight 8.
        highest = degree_groups[0 if kind==2 else 4]
        for i,j in combinations_with_replacement(highest,2):
            assert not any(P.linearized(basis[i],basis[j]))
        pf6 = P.bivector_pfaffian(q)
        if kind==2:
            assert not pf6
        else:
            assert pf6 == {P.Z:97}
        rank_witness = numeric_rank_witness(q)
        assert rank_witness['rank_lower_bound'] == (4 if kind==2 else 6)
        records[str(kind)] = {
            'roots':roots, 'normal_form_parameters':list(SAMPLE),
            'linear_family_dimension':15, 'pairwise_Jacobi_identities':120,
            'G_orbit':g, 'H_orbit':h, 'orbit_plus_three_parameters':saturation,
            'orbit_weight_dimensions':orbit_weights,
            'graded_Jacobi':by_weight, 'uniform_weight_one_target':target_rank,
            'generic_full_tangent_dimension':sum(expected_kernels),
            'generic_relative_normal_dimension':sum(expected_kernels)-21,
            'all_relative_normal_weights_equal_one':True,
            'higher_weight_linear_maps_injective':True,
            'finite_relative_equation_degree_upper_bound':7,
            'full_relative_equations_expanded_or_decomposed':False,
            'Poisson_rank_witness':rank_witness,
        }
    rank_drop_samples = []
    for kind, triple, expected in [(2,(1,1,1),2), (2,(-1,1,1),2),
                                   (3,(-1,1,1),2), (3,(1,1,1),6)]:
        _, _, normal = normal_form(kind)
        q = normal[0]
        for c, direction in zip(triple, normal[1:]):
            q = P.badd(q, direction, c)
        if expected == 2:
            for indices in combinations(range(6), 4):
                assert not P.polynomial_pfaffian([[P.entry(q,i,j) for j in indices]
                                                  for i in indices])
        assert numeric_rank_witness(q)['rank_lower_bound'] == expected
        rank_drop_samples.append({'kind': kind, 'parameters': triple,
                                  'Poisson_rank': expected})
    return json.loads(json.dumps({'schema_version':2,
        'normal_form_carrier_Pfaffian':'a^2+b^2+c^2+2*a*b*c-1',
        'generic_orbit_ambiguity':'permutations and even sign changes',
        'normalized_beta_all_matrix_identities':all_matrix_identities,
        'rank_drop_samples':rank_drop_samples,
        'W_chart_degree_dimensions':[15,66,90,66,15], 'families':records}))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: A2/A3 normal forms, all-matrix rank criteria, relative dimensions 44/40, degree bound 7')
