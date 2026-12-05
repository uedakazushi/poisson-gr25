#!/usr/bin/env python3
"""A 25-dimensional component of generic rank four, containing D_20.

The explicit five-parameter quadratic family is checked in all eleven
parameter/chart variables.  A sequential exact membership certificate
proves dim V(I_2)_{x4*x17} <= 5 for the 18-variable quadratic obstruction
ideal at q.  Together with the equidimensional tangent-cone argument in
the manuscript, this supplies the component upper bound 25.

No CAS is needed for verification.  The input obstruction basis is reused
from nilpotent_component.json and recomputed directly from the Jacobi map.
The stated orbit and tangent dimensions concern the specified sample;
generic orbit dimension and global exhaustion are not asserted.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

import polyvectors as P
from verify_pure_twenty import open_orbit_point,exact_rank_certificate
from verify_nilpotent_component import (from_B,obstruction_projection,
    quadratic_obstructions,parse_polynomial,add_product,dp_key)
from verify_components import PRIME

DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'rank_four_twenty_five.json'
NORMAL_INDICES=[4,12,13,14,17]
INPUTS={
    (0,):{18:1,4:1}, (1,):{12:1}, (2,):{16:1,13:-1},
    (3,):{17:1}, (4,):{234:1},
    (0,0):{26:-1,40:-1}, (0,1):{34:-1},
    (0,2):{35:1,38:-1}, (0,3):{39:-1},
}
SAMPLE_PARAMETERS=[1,2,3,4,5]


def joint_family(q,terms):
    out=[{(0,)*5+m:c for m,c in p.items()} for p in q]
    for mon,bivector in terms.items():
        exponent=[0]*5
        for i in mon:exponent[i]+=1
        for k,polynomial in enumerate(bivector):
            for m,c in polynomial.items():
                key=tuple(exponent)+m;out[k][key]=out[k].get(key,0)+c
                if not out[k][key]:del out[k][key]
    return out


def jacobi_joint(q):
    result=[]
    for i,j,k in P.triples:
        polynomial={}
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            for ell in range(6):
                polynomial=P.add(polynomial,P.mul(P.entry(q,a,ell),
                    P.diff(P.entry(q,b,c),5+ell)))
        result.append(polynomial)
    return result


def pfaffian_joint(matrix):
    size=len(matrix)
    if size==0:return {(0,)*11:1}
    if size==2:return matrix[0][1].copy()
    out={}
    for j in range(1,size):
        ids=[i for i in range(size) if i not in (0,j)]
        out=P.add(out,P.mul(matrix[0][j],
            pfaffian_joint([[matrix[a][b] for b in ids] for a in ids])),(-1)**(j+1))
    return out


def specialize(q,terms,parameters):
    out=q
    for mon,bivector in terms.items():
        coefficient=1
        for i in mon:coefficient*=parameters[i]
        out=P.badd(out,bivector,coefficient)
    return out


def localization_bound(quadrics,witness):
    generators=[parse_polynomial(s) for s in witness['dimension_polynomials']]
    powers=witness['localizing_powers']
    grouped=[[] for _ in generators]
    for i,j,p in witness['sequential_membership_lifts']:
        assert 0<=i<len(quadrics)+j
        grouped[j].append((i,parse_polynomial(p)))
    available=list(quadrics)
    for j,g in enumerate(generators):
        shift=tuple(sorted([4,17]*powers[j]))
        target={tuple(sorted(m+shift)):c for m,c in g.items()}
        total={}
        for i,coefficient in grouped[j]:add_product(total,coefficient,available[i])
        assert total==target, 'A sequential localization identity failed.'
        available.append(g)
    supports=[frozenset(max(g,key=dp_key)) for g in generators]
    assert [sorted(s) for s in supports]==witness['leading_supports']
    checks=0
    for ids in combinations(range(18),6):
        assert any(s<=set(ids) for s in supports)
        checks+=1
    independent=witness['independent_five_subset']
    assert len(set(independent))==5 and not any(s<=set(independent) for s in supports)
    return {'localizer':'x4*x17','localized_obstruction_dimension_upper_bound':5,
            'sequential_exact_membership_identities':len(generators),
            'maximum_localizing_power':max(powers),'six_subset_checks':checks,
            'initial_monomial_ideal_dimension':5}


def compute(witness):
    q=open_orbit_point();terms={mon:from_B(r) for mon,r in INPUTS.items()}
    joint=joint_family(q,terms)
    assert all(len(m)==11 for p in joint for m in p)
    assert not any(jacobi_joint(joint))
    assert not pfaffian_joint([[P.entry(joint,i,j) for j in range(6)] for i in range(6)])
    orbit=[P.lie_derivative(f,q) for f in P.vectors]
    derivatives=[terms[(i,)] for i in range(5)]
    family=exact_rank_certificate([P.sparse_column(v) for v in orbit+derivatives])
    assert family['rank_Q']==25

    nil=json.loads((DEFAULT_CERTIFICATE.parent/'nilpotent_component.json').read_text())
    original=nil['dimension_bound_witness']
    normals=[from_B(r) for r in original['normal_B_coefficients']]
    for i,n in enumerate(NORMAL_INDICES):assert derivatives[i]==normals[n]
    assert all(not any(P.linearized(q,n)) for n in normals)
    jacobi_columns=[P.sparse_column(P.linearized(q,b)) for b in P.B]
    linear_rank,projection=obstruction_projection(jacobi_columns)
    assert linear_rank==214
    assert P.rank_columns([P.sparse_column(v) for v in orbit+normals])==38
    quadrics=quadratic_obstructions(normals,projection)
    assert quadrics==[{tuple(m):c for m,c in row}
                     for row in original['quadratic_obstruction_generators']]
    bound=localization_bound(quadrics,witness)
    # The arc parameters t*(1,2,3,4,5) have normal tangent with h=1*5.
    assert SAMPLE_PARAMETERS[0]*SAMPLE_PARAMETERS[4]==5

    sample=specialize(q,terms,SAMPLE_PARAMETERS)
    assert not any(P.linearized(sample,sample))
    sample_orbit=exact_rank_certificate(
        [P.sparse_column(P.lie_derivative(f,sample)) for f in P.vectors])
    assert sample_orbit['rank_Q']==22
    sample_jacobi=exact_rank_certificate(
        [P.sparse_column(P.linearized(sample,b)) for b in P.B])
    assert sample_jacobi['rank_Q']==225
    chart_point=[1,0,0,1,2,3];rank_witness=None
    for ids in combinations(range(6),4):
        matrix=[[P.evaluate(P.entry(sample,i,j),chart_point) for j in ids] for i in ids]
        pf=P.pfaffian(matrix)
        if pf:
            rank_witness={'chart_point':chart_point,'indices_zero_based':ids,'pfaffian':pf};break
    assert rank_witness is not None
    return {'date':'2026-12-06','version':'v0.4','prime':PRIME,
            'component_name':'C_25_4','component_dimension':25,'generic_Poisson_rank':4,
            'family_parameter_count':5,'family_total_parameter_degree':2,
            'all_eleven_variable_Jacobi_coefficients_zero':True,
            'full_family_Pfaffian_identically_zero':True,
            'normal_indices':NORMAL_INDICES,'base_family_differential':family,
            'localization_bound':bound,'arc_localizer_value':5,
            'sample_parameters':SAMPLE_PARAMETERS,'sample_orbit':sample_orbit,
            'sample_Jacobi':sample_jacobi,'sample_Poisson_tangent_dimension':27,
            'rank_four_witness':rank_witness,
            'upper_bound_uses_reduced_equidimensional_tangent_cones':True,
            'generic_orbit_dimension_claimed':False,
            'global_component_exhaustion_claimed':False}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    stored=json.loads(DEFAULT_CERTIFICATE.read_text());witness=stored['localization_witness']
    result=compute(witness);output={'localization_witness':witness,'computed_results':result}
    encoded=json.dumps(output,ensure_ascii=False,indent=2)+'\n'
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(encoded);print('Wrote',DEFAULT_CERTIFICATE)
    else:assert json.loads(encoded)==stored
    print('PASS: C_25_4 is a 25-dimensional component of generic rank four.')
    print('Five-parameter quadratic family; exact localization bound five in the normal slice.')
    print('Sample orbit dimension 22 and Poisson tangent dimension 27; generic orbit not asserted.')


if __name__=='__main__':
    main()
