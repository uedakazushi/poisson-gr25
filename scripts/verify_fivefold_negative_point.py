#!/usr/bin/env python3
"""A fifth fifteen-dimensional component at the negative rho resonance.

Use all 126 Euler directions. The 15-dimensional G orbit and all 109 image
variables leave exactly two normal parameters. Their full quadratic cokernel
has rank three, so the complete residual ideal is (x,y)^2 by Nakayama.
The same representative has a polynomial Poisson product chart, whose exact
brackets give its full rational centre and all leaves in the standard chart.
No finite jet is used as a substitute for the completed-ideal argument.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_strata as T
C,R,L,P,V,F = T.C,T.R,T.L,T.P,T.V,T.F
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_negative_point.json'
DIRECTION={106:F(1),90:F(1,32)}


def encode(row):
    return C.B.encode(row)


def compute():
    E,_,_,lie=R.W.C.chart_model()
    euler=L.Span()
    for i,e in enumerate(E):euler.add(P.sparse_column(e),i)
    def coordinates(polyvector):
        remainder,row=euler.solve(P.sparse_column(polyvector))
        assert not remainder
        return row
    base={i:F(str(c)) for i,c in C.family(S.Integer(-1)).items()}
    row=dict(base);L.accumulate(row,DIRECTION,1)
    base_vector=V.combine(base,E);direction=V.combine(DIRECTION,E)
    q=V.combine(row,E)
    assert not any(P.linearized(base_vector,base_vector))
    assert not any(P.linearized(base_vector,direction))
    assert not any(P.linearized(direction,direction))
    assert not any(P.linearized(q,q))
    torus_weights=T.weights([-1,1,0,1,-1])
    assert {torus_weights[i] for i in base}=={0}
    assert {torus_weights[i] for i in DIRECTION}=={-1}

    derivative,orbit=L.Span(),L.Span();orbit_rows=[]
    for i,e in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(q,e)),i)
    for i,field in enumerate(lie):
        r=coordinates(P.lie_derivative(field,q))
        orbit_rows.append(r);orbit.add(r,i)
    assert len(derivative)==109 and len(orbit)==15 and not orbit.relations
    orbit.add(row,15)
    assert len(orbit)==15 and orbit.relations==[{15:F(1),12:F(1)}]
    H_relation=dict(orbit.relations[0])
    normals=[]
    for r in derivative.relations:
        if orbit.add(r,16+len(normals))[0]:normals.append(r)
    assert len(normals)==2 and len(orbit)==17
    assert [max(r) for r in normals]==[98,100]
    normal_vectors=[V.combine(r,E) for r in normals]
    assert all(not any(P.linearized(q,v)) for v in normal_vectors)
    weights=T.weights([1,0,0,-1,0],1)
    assert all({weights[i] for i in r}=={1} for r in normals)
    full=L.Span()
    for r in orbit_rows+normals:
        assert full.add(r,len(full))[0]
    for i in derivative.selected:
        assert full.add({i:F(1)},len(full))[0]
    assert len(full)==126

    monomials=[(2,0),(1,1),(0,2)]
    cokernel_columns=[]
    for i,j in [(0,0),(0,1),(1,1)]:
        br=P.sparse_column(P.linearized(normal_vectors[i],normal_vectors[j]))
        if i==j:br={k:c*F(1,2) for k,c in br.items()}
        remainder,_=derivative.solve(br)
        cokernel_columns.append(remainder)
    quadratic_span=L.Span()
    for i,column in enumerate(cokernel_columns):quadratic_span.add(column,i)
    assert len(quadratic_span)==3
    witness_rows=sorted(quadratic_span.pivots)
    minor=S.Matrix([[S.Rational(str(c.get(key,0))) for c in cokernel_columns]
                    for key in witness_rows])
    determinant=minor.det();assert determinant!=0
    coefficient_rows={}
    for m,column in zip(monomials,cokernel_columns):
        for key,c in column.items():coefficient_rows.setdefault(key,{})[m]=c
    reduced=L.reduced_rows(list(coefficient_rows.values()))
    assert reduced==[{(0,2):F(1)},{(1,1):F(1)},{(2,0):F(1)}]

    a,b,c,d,e=S.symbols('a b c d e');variables=[a,b,c,d,e]
    poisson=S.zeros(5)
    for (i,j),terms in zip(P.pairs,q):
        if i>=5 or j>=5:
            assert not terms;continue
        value=S.expand(sum(S.Rational(str(v))*S.prod(z**k for z,k in zip(variables,m[:5]))
                           for m,v in terms.items()))
        poisson[i,j]=value;poisson[j,i]=-value
    expected_entries={(0,1):a,(0,2):-b/4-d/32,(0,4):-d/2,
                      (1,2):c-e/32,(1,3):-d/2,(1,4):e/2+1,
                      (2,3):-e/4,(3,4):S.Integer(-8)}
    for i in range(5):
        for j in range(i+1,5):assert S.expand(poisson[i,j]-expected_entries.get((i,j),0))==0
    def bracket(f,g):
        return S.expand(sum(S.diff(f,x)*poisson[i,j]*S.diff(g,y)
                            for i,x in enumerate(variables) for j,y in enumerate(variables)))
    AA=a-d*d/32;BB=b+d*e/16+d/8;CC=c+e*e/64
    new=[AA,BB,CC,d,e]
    expected={(0,1):AA,(1,2):CC,(0,2):-BB/4,(3,4):S.Integer(-8)}
    for i in range(5):
        for j in range(i+1,5):assert bracket(new[i],new[j])==expected.get((i,j),0)
    assert S.Matrix([[S.diff(f,x) for x in variables] for f in new]).det()==1
    U,W,Z=S.symbols('A B C')
    inverse={a:U+d*d/32,b:W-d*e/16-d/8,c:Z-e*e/64}
    assert [S.expand(f.subs(inverse,simultaneous=True)) for f in new]==[U,W,Z,d,e]
    chart_map=[a,b+d/8,c,d,e]
    for (i,j),terms in zip(P.pairs,base_vector):
        if i>=5 or j>=5:
            assert not terms;continue
        target=S.expand(sum(S.Rational(str(v))*S.prod(z**k for z,k in zip(chart_map,m[:5]))
                            for m,v in terms.items()))
        assert bracket(chart_map[i],chart_map[j])==target
    base_derivative=L.Span()
    for i,ee in enumerate(E):base_derivative.add(P.sparse_column(P.linearized(base_vector,ee)),i)
    assert 126-len(base_derivative)==18
    h=S.expand(AA*CC+BB*BB/8)
    assert all(bracket(h,x)==0 for x in variables)
    h_minus_one=a*c+b*b/8-c*d*d/32+a*e*e/64+b*d*e/64
    assert S.expand(h-h_minus_one-b*d/32-d*d*e/512-d*d/512)==0
    h0=S.symbols('h')
    assert S.expand((U*Z+W*W/8).subs(Z,(h0-W*W/8)/U))==h0
    # Dense rational Darboux chart, and hence rank four there.
    darboux=[AA,BB/AA,d,-e/8]
    for i in range(4):
        for j in range(i+1,4):
            assert S.cancel(bracket(darboux[i],darboux[j])-(1 if (i,j) in [(0,1),(2,3)] else 0))==0
    s=S.symbols('s0:9')
    Q=s[0]*s[8]+S.Rational(9,8)*s[5]**2+S.Rational(1,32)*s[3]*s[7]-S.Rational(1,64)*s[1]*s[6]
    cubic=Q*s[8]+s[5]*s[7]*s[8]/32-s[6]*s[7]**2/512+s[7]**2*s[8]/512
    sections=[a*c-b*b,a*e-b*d,a,b*e-c*d,-c,b,-e,d,S.Integer(1)]
    assert S.expand(cubic.subs(dict(zip(s,sections)))-h)==0
    return {'version':'v0.28','date':'2026-12-07','field':'Q',
      'representative_Euler_coordinates':encode(row),'line_direction_Euler_coordinates':encode(DIRECTION),
      'all_line_Jacobi_coefficients_zero':True,'line_direction_G_torus_weight':-1,
      'all_126_Euler_directions_retained':True,'full_image_rank':109,'full_tangent_dimension':17,
      'G_H_orbit_dimensions':[15,15],'G_Lie_stabilizer_dimension':0,
      'H_stabilizer_Lie_relation':encode(H_relation),
      'full_normal_Euler_coordinates':[encode(r) for r in normals],
      'normal_H_torus_weights':[1,1],'full_coordinate_differential_rank':126,
      'image_Euler_indices':derivative.selected,'quadratic_monomial_order':[list(m) for m in monomials],
      'quadratic_cokernel_rank':3,
      'nonzero_minor_Jacobi_rows':[[int(i),list(m)] for i,m in witness_rows],
      'nonzero_minor_matrix':[[str(v) for v in minor.row(i)] for i in range(3)],
      'nonzero_minor_determinant':str(determinant),
      'full_residual_ideal_via_formal_slice_and_Nakayama':'(x^2,x*y,y^2)',
      'completed_local_ring':'C[[u1,...,u15,x,y]]/(x^2,x*y,y^2)',
      'unique_full_component_dimension':15,'generic_multiplicity':3,
      'generic_transverse_Hilbert_function':[1,2],'Cohen_Macaulay_type':2,
      'component_name':'C^{rho,0}_{15}','full_component_lower_bound':12,
      'component_separation':'dimension, general G orbit dimension 15 vs 14, multiplicities 3 vs 1 or 2',
      'polynomial_product_coordinates':list(map(str,new)),
      'polynomial_product_inverse':{str(k):str(v) for k,v in inverse.items()},
      'linear_product_parameter_k':'-1/8','Casimir':str(h),
      'global_Casimir_numerator_cubic_section':str(cubic),'global_Casimir_denominator':'s8^3',
      'all_bracket_and_inverse_identities_verified':True,
      'rational_function_field':'C(h)(A,B,d,e)','full_rational_Poisson_centre':'C(h)',
      'dense_rational_Darboux_coordinates':list(map(str,darboux)),
      'chart_leaves':'nonzero h: one smooth rational fourfold; zero h: punctured quadric cone times A2 and vertex times A2',
      'generic_leaf_closure_rational':True,'projective_boundary_leaves_not_classified':True,
      'polynomial_Poisson_chart_isomorphism_to_q_minus_one':list(map(str,chart_map)),
      'q_minus_one_full_tangent_dimension':18,
      'chart_isomorphism_does_not_extend_to_global_Poisson_isomorphism':True,
      'full_finite_stabilizer_not_determined_here':True,'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: negative point full square-zero triple completion, twelfth component, full centre and rational leaves.')
