#!/usr/bin/env python3
"""A 20-dimensional irreducible component of the pure W_- Poisson scheme.

This verifies a linear six-parameter family through a rank-two divisor
point, its orbit and Jacobi ranks, and a rank-four open-orbit representative.
An explicit compatible mixed two-parameter family proves that this pure
component is NOT a component of the full Poisson scheme.  Its containment
in the previously listed mixed components, and pure-sector exhaustion,
are not decided.

All polynomial identities and all reported rational ranks are exact.
Nonzero minors modulo 65521 are additionally recorded as short rank
certificates.  Only Python's standard library and the repository core are
required.  Default: compare with certificates/pure_twenty.json.
"""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

import polyvectors as P
from verify_bd_components import rational_kernel
from verify_borel_reduction import reflection
from verify_components import minor_certificate, PRIME

DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'pure_twenty.json'
FORM_PAIRS=list(combinations(range(1,5),2))


def divisor_point():
    return P.badd(P.wedge(P.vf(0,0),P.vf(0,1)),
                  P.wedge(P.vf(0,2),P.vf(0,3)))


def vertical_family():
    """B(e_5,t), for t in wedge^2 ann(e_1); indices in code are zero-based."""
    return [P.wedge(P.vf(4,i),P.vf(4,j)) for i,j in FORM_PAIRS]


def open_orbit_point():
    # t=2(e_2^* wedge e_4^* - e_3^* wedge e_5^*), in one-based notation.
    q=divisor_point()
    q=P.badd(q,P.wedge(P.vf(4,1),P.vf(4,3)),2)
    return P.badd(q,P.wedge(P.vf(4,2),P.vf(4,4)),-2)


def mixed_directions():
    # One-based formulas: 2 E_12 wedge E_42, 2 E_43 wedge E_53.
    return [P.badd(v,v) for v in
            (P.wedge(P.vf(0,1),P.vf(3,1)),
             P.wedge(P.vf(3,2),P.vf(4,2)))]


def exact_rank_certificate(columns):
    rank,_=rational_kernel(columns)
    minor=minor_certificate(columns)
    assert rank==minor['rank_mod_prime']
    return {'rank_Q':rank,'nonzero_minor':minor}


def compute():
    pi=divisor_point()
    directions=vertical_family()
    q=open_orbit_point()
    for v in [pi,q]+directions:
        assert not any(P.badd(reflection(v),v))
    checks=0
    for a,b in combinations_with_replacement([pi]+directions,2):
        assert not any(P.linearized(a,b))
        checks+=1
    assert checks==28

    # A basis of the 126-dimensional W_- representation.
    candidates=[P.badd(v,reflection(v),-1) for v in P.B]
    dim,selected,_=P.rank_columns([P.sparse_column(v) for v in candidates],
                                 keep_certificate=True)
    assert dim==126
    pure_basis=[candidates[i] for i in selected]
    base_orbit=[P.lie_derivative(f,pi) for f in P.vectors]
    base_tangent=exact_rank_certificate(
        [P.sparse_column(v) for v in base_orbit+directions])
    assert base_tangent['rank_Q']==20
    assert all(not any(P.linearized(pi,v)) for v in base_orbit+directions)
    pure_base=exact_rank_certificate(
        [P.sparse_column(P.linearized(pi,v)) for v in pure_basis])
    assert pure_base['rank_Q']==106
    base_orbit_rank=exact_rank_certificate([P.sparse_column(v) for v in base_orbit])
    assert base_orbit_rank['rank_Q']==14

    q_orbit=[P.lie_derivative(f,q) for f in P.vectors]
    q_orbit_rank=exact_rank_certificate([P.sparse_column(v) for v in q_orbit])
    assert q_orbit_rank['rank_Q']==20
    mixed=mixed_directions()
    for v in mixed:
        assert not any(P.badd(reflection(v),v,-1))
    for a,b in combinations_with_replacement([q]+mixed,2):
        assert not any(P.linearized(a,b))
    mixed_family=exact_rank_certificate(
        [P.sparse_column(v) for v in q_orbit+mixed])
    assert mixed_family['rank_Q']==22
    pure_q=exact_rank_certificate(
        [P.sparse_column(P.linearized(q,v)) for v in pure_basis])
    assert pure_q['rank_Q']==106
    full_q=exact_rank_certificate(
        [P.sparse_column(P.linearized(q,v)) for v in P.B])
    assert full_q['rank_Q']==214
    full_base=exact_rank_certificate(
        [P.sparse_column(P.linearized(pi,v)) for v in P.B])
    assert full_base['rank_Q']==172

    # The general member has rank four.  Checking a single chart point
    # cannot establish an upper bound, so the full Pfaffian is expanded.
    assert not P.bivector_pfaffian(q)
    chart_point=[1,0,0,1,2,3]
    indices=(0,1,4,5)
    matrix=[[P.evaluate(P.entry(q,i,j),chart_point) for j in indices] for i in indices]
    rank_four_pfaffian=P.pfaffian(matrix)
    assert rank_four_pfaffian==-12
    for indices2 in combinations(range(6),4):
        assert not P.polynomial_pfaffian([[P.entry(pi,i,j) for j in indices2]
                                         for i in indices2])
    assert any(pi)

    # Big-cell expression from the text:
    # A(pi)= (1+p_34) (a,c,e)^t(a,c,e),
    # A(q)=A(pi)+2(p_24-p_35) e_3 e_3^t.
    vec=[P.variable(i) for i in (0,2,4)]
    f=P.add({P.Z:1},P.plucker[P.plucker_pairs.index((2,3))])
    h=P.add(P.plucker[P.plucker_pairs.index((1,3))],
            P.plucker[P.plucker_pairs.index((2,4))],-1)
    for i in range(3):
        for j in range(3):
            expected=P.mul(f,P.mul(vec[i],vec[j]))
            assert not P.add(P.entry(pi,2*i,2*j+1),expected,-1)
            if i==j==2:expected=P.add(expected,h,2)
            assert not P.add(P.entry(q,2*i,2*j+1),expected,-1)

    return {
        'date':'2026-12-06','version':'v0.4','prime':PRIME,
        'sector':'W_minus_R_eigenvalue_minus_one',
        'pure_component_dimension':20,'full_component_claimed':False,
        'proven_not_a_full_Poisson_component':True,
        'compatible_pair_checks':checks,
        'six_parameter_form_pairs_zero_based':FORM_PAIRS,
        'pure_basis_selected_B_indices':selected,
        'base_orbit':base_orbit_rank,
        'base_family_differential':base_tangent,
        'base_pure_Jacobi':pure_base,
        'base_full_Jacobi':full_base,
        'base_pure_tangent_dimension':20,'base_full_tangent_dimension':80,
        'open_orbit':q_orbit_rank,
        'mixed_family_compatible_pair_checks':6,
        'mixed_family_differential':mixed_family,
        'open_orbit_pure_Jacobi':pure_q,
        'open_orbit_full_Jacobi':full_q,
        'open_orbit_pure_tangent_dimension':20,
        'open_orbit_full_tangent_dimension':38,
        'generic_rank':4,'full_pfaffian_identically_zero':True,
        'rank_four_witness':{'chart_point':chart_point,
                             'indices_zero_based':list(indices),
                             'pfaffian':rank_four_pfaffian},
        'all_pure_components_classified':False,
        'contained_in_a_larger_mixed_family':True,
        'containment_in_previously_listed_mixed_components_decided':False,
    }


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    result=compute()
    encoded=json.dumps(result,ensure_ascii=False,indent=2)+'\n'
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(encoded)
        print('Wrote',DEFAULT_CERTIFICATE)
    else:
        assert json.loads(encoded)==json.loads(DEFAULT_CERTIFICATE.read_text()), \
            'Stored certificate differs from the exact recomputation.'
    print('PASS: pure W_- component dimension 20; open orbit 20; generic rank 4.')
    print('Exact Jacobi ranks: base pure/full 106/172; open orbit pure/full 106/214.')
    print('The pure component lies in a larger mixed family (differential rank 22).')
    print('Containment in C_nil is proved in verify_nilpotent_component.py; other containments remain open.')


if __name__=='__main__':
    main()
