#!/usr/bin/env python3
"""Identify the dimension-16 E/F-intersection branch with the existing Z1.

Rebuild the exact four-parameter family from its source verifier, carry a
full-tangent-16 rational sample by an explicit omega-preserving group
element, and compare all 126 Euler coefficients with Cartan + ray r1.
The identification of the entire irreducible component uses smoothness of
this sample; membership of one arbitrary singular sample would not suffice.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_intersection_local as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ef_component.json'
L,P,V,F=M.L,M.P,M.V,M.F


def compute():
    E,_,_,lie=M.C.C.chart_model()
    qrow={i:F(value) for i,value in M.BASE.items()}
    q=V.combine(qrow,E)
    image=L.Span()
    euler=L.Span()
    for i,e in enumerate(E):
        image.add(P.sparse_column(P.linearized(q,e)),i)
        euler.add(P.sparse_column(e),i)
    normals=[{i:F(value) for i,value in n.items()} for n in M.NORMALS]
    # This regenerates the family and the all-direction rank witnesses.
    family=M.integrated_four_family(qrow,E,lie,image,normals)
    source={i:S.Rational(value) for i,value in family['sample_Euler_coefficients']}
    assert family['sample_tangent_G_H_family_dimensions']==[16,12,13,16]
    assert family['origin_H_and_family_rank']['rank']==16

    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1
    omega[3,0]=omega[4,1]=-1
    g=S.Matrix([
        [0,0,0,4,-S.Rational(1,2)],
        [-S.Rational(1,2),-4,0,0,0],
        [1,0,1,0,0],
        [-S.Rational(1,8),1,0,0,0],
        [0,0,0,-1,-S.Rational(1,8)],
    ])
    assert g.T*omega*g==omega and g.det()==1
    target=M.X.A.pullback(g,source,S.Integer(1))
    expected={19:S.Rational(3,2),45:S.Rational(1,2),52:S.Rational(1,2),
              62:S.Rational(3,16),77:S.Rational(7,8),82:S.Rational(1,8),
              93:S.Rational(-1,2),95:S.Rational(1,2)}
    M.X.A.equal(target,expected)
    M.X.A.equal(M.X.A.pullback(g.inv(),target,S.Integer(1)),source)
    target_bivector=V.combine({i:F(str(value)) for i,value in target.items()},E)
    assert not any(P.linearized(target_bivector,target_bivector))
    assert all(not any(P.lie_derivative(lie[i],target_bivector)) for i in (12,13,14))

    cartan=[]
    for i,j in [(12,13),(12,14),(13,14)]:
        remainder,row=euler.solve(P.sparse_column(P.wedge(lie[i],lie[j])))
        assert not remainder
        cartan.append(row)
    coefficients=[F(3,16),F(1,5),F(-3,40)]
    canonical={19:F(27,16)}
    for scalar,row in zip(coefficients,cartan):
        L.accumulate(canonical,row,scalar)
    assert canonical=={i:F(str(value)) for i,value in target.items()}
    assert V.RAYS[1]==[1,0,0,0,0]
    assert family['sample_full_Jacobi_rank']['rank']==110
    target_rank,target_rank_certificate=M.X.G.rank_witness([
        P.sparse_column(P.linearized(target_bivector,e)) for e in E])
    assert 126-len(target_rank)==16

    # The complete connected stabilizer is already reconstructed by the
    # family verifier. Check that this same group element carries all three
    # generators to the chosen standard diagonal torus.
    stabilizers=[S.Matrix(matrix) for matrix in family['sample_G_stabilizer_matrices']]
    transformed=[g.inv()*matrix*g for matrix in stabilizers]
    assert all(matrix==S.diag(*matrix.diagonal()) for matrix in transformed)
    diagonal_span=L.Span()
    for i,row in enumerate(V.DIAGONALS):
        diagonal_span.add({j:F(value) for j,value in enumerate(row) if value},i)
    coordinates=[]
    for matrix in transformed:
        remainder,row=diagonal_span.solve({j:F(str(matrix[j,j])) for j in range(5) if matrix[j,j]})
        assert not remainder
        coordinates.append(row)
    assert L.rank(coordinates)==3

    sources=['verify_fivefold_ef_component.py','verify_fivefold_ef_intersection_local.py',
             'verify_fivefold_rho_stabilizers.py','verify_intrinsic_fivefold.py',
             'verify_fivefold_constant_strata.py','polyvectors.py']
    return {
        'date':'2026-12-08','version':'v0.42','field':'Q',
        'four_family_sample_parameter_order':['a','c','d','w'],
        'four_family_sample_parameter_values':['1','1','1','1'],
        'four_family_regenerated_and_full_Jacobi_reverified':True,
        'source_all_Euler_coefficients':M.encode(source),
        'source_full_tangent_G_H_family_dimensions':[16,12,13,16],
        'source_full_Jacobi_rank':family['sample_full_Jacobi_rank'],
        'group_matrix':M.X.matrix_encode(g),
        'group_matrix_inverse':M.X.matrix_encode(g.inv()),
        'group_matrix_preserves_omega':True,'group_matrix_determinant':'1',
        'full_Euler_transport_and_inverse_identity':True,
        'target_all_Euler_coefficients':M.encode(target),
        'target_standard_torus_invariance':True,
        'Cartan_basis_order':['H0 wedge H1','H0 wedge H2','H1 wedge H2'],
        'standard_diagonal_basis':list(map(list,V.DIAGONALS)),
        'Cartan_basis_Euler_coordinates':list(map(M.encode,cartan)),
        'target_Cartan_coefficients':list(map(str,coefficients)),
        'target_complement_Euler_index':19,'target_ray_index':1,
        'target_ray_coefficient':'27/16',
        'target_full_Jacobi_rank':target_rank_certificate,
        'transformed_stabilizer_diagonal_matrices':list(map(M.X.matrix_encode,transformed)),
        'transformed_stabilizer_Cartan_coordinates':list(map(M.encode,coordinates)),
        'all_four_family_H_saturation_closure_identified_as':'Z1',
        'component_identification_uses_regular_sample_and_irreducible_components':True,
        'E_F_intersection_unique_top_formal_branch_identified_as':'completion of Z1',
        'Z1_is_regular_at_original_E_F_intersection':True,
        'other_global_components_of_dimension_at_least_16_through_original_point':False,
        'global_component_lower_bound_increased':False,
        'remaining_lower_dimensional_branches_and_primary_structure_undetermined':True,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources},
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: E/F dimension-16 component is Z1; full Euler transporter and smooth-branch identification.')
