#!/usr/bin/env python3
"""Reproduce the four component certificates with exact integer arithmetic.

Default: recompute and compare with certificates/components.json.
--write-certificate: replace that reproducible certificate with the result.
No optional package, network access, or random input is used.

Finite-field nonzero minors prove the stated lower bounds in characteristic
zero. The matching upper bounds, and hence the component statements, use the
geometric arguments in the manuscript; this script is not a formal proof
assistant and does not determine every irreducible component of Poiss(X).
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import prod
from pathlib import Path
import json

import polyvectors as P

PRIME=65521
TORUS_COEFFICIENTS=[1,3,7,11,17,23]
GAUSSIAN_MATRIX=[
    [1,0,0,0,0, 2,-2, 0, 0,2],
    [0,1,0,0,0, 0, 1,-1,-2,1],
    [0,0,1,0,0, 0,-2, 1, 1,0],
    [0,0,0,1,0,-1, 1, 2, 0,1],
    [0,0,0,0,1,-1,-1,-1,-2,0],
]
DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'components.json'


def weyl_dimension(weight):
    return int(prod(Fraction(weight[i]-weight[j]+j-i,j-i)
                    for i in range(5) for j in range(i+1,5)))


def dimension_check():
    values=[]
    for p in range(7):
        total=0
        for a in range(4):
            b=p-a
            if not 0<=b<=a:
                continue
            weight=tuple(int(a>=j)+int(b>=j) for j in range(1,4))+(-b,-a)
            total+=weyl_dimension(weight)
        values.append(total)
    assert values==[1,24,252,1248,2877,3024,1176]
    assert weyl_dimension((2,0,0,-1,-1))==126
    assert weyl_dimension((1,1,0,0,-2))==126
    return values


def gaussian_highest_weight_check():
    # Zero-based Pluecker indices; the order of the five sections matters.
    data=[
        ([(1,3),(1,4),(2,3),(2,4),(3,4)],(0,3),(0,4),1),
        ([(0,4),(1,4),(2,4),(3,4),(2,3)],(0,4),(1,4),-1),
    ]
    for edges,A,B,sign in data:
        actual=P.gaussian([P.plucker[P.plucker_pairs.index(e)] for e in edges])
        expected=P.wedge(P.vf(*A),P.vf(*B))
        assert any(expected)
        assert all(not P.add(a,b,-sign) for a,b in zip(actual,expected))
    return True


def minor_certificate(columns):
    rank,cols,rows=P.rank_columns(columns,p=PRIME,keep_certificate=True)
    determinant=P.minor_determinant(columns,rows,cols,p=PRIME)
    assert determinant!=0
    return {'rank_mod_prime':rank,'columns':cols,'rows':rows,
            'determinant_mod_prime':determinant}


def jacobi_certificate(bivector):
    assert not any(P.linearized(bivector,bivector)), 'Jacobi identity failed over Z.'
    columns=[P.sparse_column(P.linearized(bivector,Q)) for Q in P.B]
    return minor_certificate(columns)


def standard_certificate():
    torus=[P.wedge(P.vectors[i],P.vectors[j]) for i,j in combinations(range(20,24),2)]
    bivector=P.standard()
    for a,Q in zip(TORUS_COEFFICIENTS,torus):
        bivector=P.badd(bivector,Q,a)
    jacobi=jacobi_certificate(bivector)
    assert jacobi['rank_mod_prime']==225
    orbit=[P.lie_derivative(F,bivector) for F in P.vectors]
    assert all(not any(Q) for Q in orbit[20:]), 'Cartan invariance failed.'
    assert all(not any(P.linearized(bivector,Q)) for Q in orbit)
    orbit_rank=P.rank_columns(map(P.sparse_column,orbit),p=PRIME)
    assert orbit_rank==20
    family=minor_certificate([P.sparse_column(Q) for Q in orbit+torus+[P.standard()]])
    assert family['rank_mod_prime']==27
    point=[1,2,3,5,7,11]
    matrix=[[P.evaluate(P.entry(bivector,i,j),point) for j in range(6)] for i in range(6)]
    pfaffian=P.pfaffian(matrix)
    assert pfaffian!=0
    return {'torus_coefficients':TORUS_COEFFICIENTS,'jacobi':jacobi,'family':family,
            'orbit_rank_mod_prime':orbit_rank,
            'rank_six_witness':{'point':point,'pfaffian':pfaffian}}


def gaussian_certificate():
    sections=[P.linear_combination(row,P.plucker) for row in GAUSSIAN_MATRIX]
    bivector=P.gaussian(sections)
    jacobi=jacobi_certificate(bivector)
    assert jacobi['rank_mod_prime']==226
    # Scale plus 25 graph variations are all affine-cone tangent directions.
    family=[bivector]
    for i in range(5):
        for j in range(5,10):
            variation=sections.copy()
            variation[i]=P.plucker[j]
            family.append(P.gaussian(variation))
    family_cert=minor_certificate([P.sparse_column(Q) for Q in family])
    assert family_cert['rank_mod_prime']==26
    orbit=minor_certificate([P.sparse_column(P.lie_derivative(F,bivector))
                             for F in P.vectors])
    assert orbit['rank_mod_prime']==24
    return {'section_matrix':GAUSSIAN_MATRIX,'jacobi':jacobi,'family':family_cert,
            'orbit':orbit}


def single_arrow_basis():
    torus=[P.wedge(P.vectors[i],P.vectors[j]) for i,j in combinations(range(20,24),2)]
    return [
        P.badd(P.standard(),torus[1]),
        P.badd(P.badd(torus[0],torus[1],2),torus[3]),
        P.badd(torus[4],torus[2],2),
        P.badd(torus[5],torus[2],-1),
        P.wedge(P.vf(1,0),P.vf(1,2)),
    ]


def single_arrow_certificate():
    family_basis=single_arrow_basis()
    # All 15 self/pair brackets vanish exactly, proving the whole linear family.
    assert all(not any(P.linearized(A,A)) for A in family_basis)
    assert all(not any(P.linearized(A,B)) for A,B in combinations(family_basis,2))
    parameters=[1,7,11,17,1]  # lambda,a,b,c,t
    bivector=[{} for _ in P.pairs]
    for c,Q in zip(parameters,family_basis):
        bivector=P.badd(bivector,Q,c)
    jacobi=jacobi_certificate(bivector)
    assert jacobi['rank_mod_prime']==227
    orbit=[P.lie_derivative(F,bivector) for F in P.vectors]
    orbit_cert=minor_certificate([P.sparse_column(Q) for Q in orbit])
    assert orbit_cert['rank_mod_prime']==21
    family_cert=minor_certificate([P.sparse_column(Q) for Q in orbit+family_basis])
    assert family_cert['rank_mod_prime']==25
    point=[1,2,3,5,7,11]
    matrix=[[P.evaluate(P.entry(bivector,i,j),point) for j in range(6)] for i in range(6)]
    pfaffian=P.pfaffian(matrix)
    assert pfaffian!=0
    return {'parameters_lambda_a_b_c_t':parameters,
            'cartan_coefficients':[7,15,5,7,11,17],
            'jacobi':jacobi,'family':family_cert,'orbit':orbit_cert,
            'rank_six_witness':{'point':point,'pfaffian':pfaffian}}


def disjoint_arrow_basis():
    torus=[P.wedge(P.vectors[i],P.vectors[j]) for i,j in combinations(range(20,24),2)]
    return [
        P.badd(P.badd(P.badd(P.standard(),torus[0]),torus[1],-1),torus[2]),
        P.badd(P.badd(torus[3],torus[0],-1),torus[1]),
        P.badd(P.badd(torus[4],torus[0]),torus[2]),
        P.badd(P.badd(torus[5],torus[1]),torus[2]),
        P.wedge(P.vf(1,0),P.vf(2,3)),
    ]


def disjoint_arrow_certificate():
    family_basis=disjoint_arrow_basis()
    assert all(not any(P.linearized(A,A)) for A in family_basis)
    assert all(not any(P.linearized(A,B)) for A,B in combinations(family_basis,2))
    # Polarize the homogeneous cubic Pfaffian: all 35 coefficients vanish.
    for i,j,k in combinations_with_replacement(range(5),3):
        A,B,C=family_basis[i],family_basis[j],family_basis[k]
        mixed=P.bivector_pfaffian(P.badd(P.badd(A,B),C))
        for U,V in [(A,B),(A,C),(B,C)]:
            mixed=P.add(mixed,P.bivector_pfaffian(P.badd(U,V)),-1)
        for U in [A,B,C]:
            mixed=P.add(mixed,P.bivector_pfaffian(U))
        assert not mixed, 'The disjoint-arrow family has a nonzero cubic Pfaffian.'
    parameters=[1,7,11,17,1]
    bivector=[{} for _ in P.pairs]
    for c,Q in zip(parameters,family_basis):
        bivector=P.badd(bivector,Q,c)
    jacobi=jacobi_certificate(bivector)
    assert jacobi['rank_mod_prime']==227
    orbit=[P.lie_derivative(F,bivector) for F in P.vectors]
    orbit_cert=minor_certificate([P.sparse_column(Q) for Q in orbit])
    assert orbit_cert['rank_mod_prime']==21
    family_cert=minor_certificate([P.sparse_column(Q) for Q in orbit+family_basis])
    assert family_cert['rank_mod_prime']==25
    point=[1,2,3,5,7,11]
    indices=[0,1,2,4]
    matrix=[[P.evaluate(P.entry(bivector,i,j),point) for j in indices] for i in indices]
    pfaffian=P.pfaffian(matrix)
    assert pfaffian!=0
    return {'parameters_lambda_a_b_c_t':parameters,
            'cartan_coefficients':[5,23,29,7,11,17],
            'jacobi':jacobi,'family':family_cert,'orbit':orbit_cert,
            'cubic_pfaffian_polarizations_zero':35,
            'rank_four_witness':{'point':point,'indices':indices,'pfaffian':pfaffian}}


def compute():
    dimensions=dimension_check()
    assert gaussian_highest_weight_check()
    action_rank=P.rank_columns(map(P.sparse_column,P.B),p=PRIME)
    assert action_rank==252
    print('Borel-Weil dimensions, Gaussian highest vectors, and action rank: verified.',flush=True)
    standard=standard_certificate()
    print('Standard component: Jacobi rank 225, family rank 27, orbit rank 20.',flush=True)
    gaussian=gaussian_certificate()
    print('Gaussian component: Jacobi rank 226, family rank 26, orbit rank 24.',flush=True)
    single_arrow=single_arrow_certificate()
    print('Single-arrow component: Jacobi rank 227, family rank 25, orbit rank 21.',flush=True)
    disjoint_arrow=disjoint_arrow_certificate()
    print('Disjoint-arrow component: Jacobi rank 227, family rank 25, generic rank 4.',flush=True)
    return {'schema_version':1,'prime':PRIME,'polyvector_dimensions':dimensions,
            'action_rank_mod_prime':action_rank,'standard':standard,'gaussian':gaussian,
            'single_arrow':single_arrow,'disjoint_arrow':disjoint_arrow}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--certificate',type=Path,default=DEFAULT_CERTIFICATE)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    certificate=compute()
    # Normalize tuples into JSON arrays before an exact structural comparison.
    normalized=json.loads(json.dumps(certificate))
    if args.write_certificate:
        args.certificate.parent.mkdir(parents=True,exist_ok=True)
        args.certificate.write_text(json.dumps(normalized,ensure_ascii=False,
                                               separators=(',',':'))+'\n')
        print('Certificate generated:',args.certificate)
    else:
        saved=json.loads(args.certificate.read_text())
        assert saved==normalized, 'Stored certificate differs from the recomputed certificate.'
        print('Stored certificate matched exactly:',args.certificate)


if __name__=='__main__':
    main()
