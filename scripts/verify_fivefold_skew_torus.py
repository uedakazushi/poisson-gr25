#!/usr/bin/env python3
"""Eight new fivefold components from the torus ker(a*b^2/rho).

Rebuild all 126 intrinsic Euler directions and the entire 11-dimensional
fixed space. Its full Jacobi ideal has 21 independent quadrics; its radical
is the intersection of eight A3 and the eight already-known maximal-torus
A4. Seven A3 have full-tangent-15 witnesses. The remaining A3 has an exact
fixed local dual-number ring, and a 12+11+103 equivariant full-coordinate
splitting identifies the entire Poisson completion with C[[15,y]]/(y^2).
Full-normalizer and generic-stabilizer arguments in the manuscript turn
these eight fixed families into eight distinct new global components.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_constant_core as K
import verify_fivefold_rho_leaves as R

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_skew_torus.json'
P,V,L,F=G.P,G.V,G.L,G.Q
SECTION_PAIRS=[(0,1),(0,2),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
FIXED=[11,19,21,45,52,62,77,82,90,93,95]
CHARACTER=(1,2,-1)


def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(c)]
            for i,c in sorted(row.items()) if c]


def matrix_encode(matrix):
    return [[str(c) for c in row] for row in matrix.tolist()]


def polynomial(row,variables):
    return S.expand(sum(S.Rational(str(c))*S.prod(variables[i] for i in mon)
                        for mon,c in row.items()))


def three_planes(u,v,w):
    """Euler rows in FIXED order. All three parameters are unrestricted."""
    return [list(map(S.sympify,row)) for row in [
        [u,w,v,-2*w,-5*w,-w,-w,-3*w,0,2*w,w],
        [u,w,0,-2*w,-5*w,-w,-w,v,0,2*w,w],
        [-u,w,u,-v,-2*v-w,-w,-w,-v-w,0,v,w],
        [-4*u,w,u,-2*v+2*w,-4*v+3*w,-w,-w,-4*v+5*w,0,v,w],
        [0,w,u,-2*w,-5*w,-w,-w,-3*w,0,v,w],
        [-2*u,w,u,-2*v+2*w,-2*v-w,-w,-w,-2*v+w,0,v,w],
        [-2*u,w,u,-v,-4*v+3*w,-w,-w,-2*v+w,0,v,w],
        [0,u,0,-2*w,-5*w,-w,-w,-3*w,v,2*w,w],
    ]]


def linear_ideal(columns,variables):
    matrix=S.Matrix.hstack(*[S.Matrix(c) for c in columns])
    return [S.expand((r.T*S.Matrix(variables))[0]) for r in matrix.T.nullspace()]


def ideal_intersection(ideals,variables):
    auxiliary=S.Symbol('intersection_variable')
    result=ideals[0]
    for other in ideals[1:]:
        basis=S.groebner([auxiliary*f for f in result]
                         +[(1-auxiliary)*f for f in other],
                         auxiliary,*variables,order='lex',domain=S.QQ)
        result=[p.as_expr() for p in basis.polys if not p.as_expr().has(auxiliary)]
    return result


def compute():
    E,_,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        remainder,row=coordinates.solve(P.sparse_column(tensor))
        assert not remainder
        return row

    vector_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0)]
    section_weights=[tuple(vector_weights[i][k]+vector_weights[j][k] for k in range(3))
                     for i,j in SECTION_PAIRS]
    characters=[tuple(sum(section_weights[j][k] for j in inds)-(2 if k==2 else 0)
                      for k in range(3)) for inds in combinations(range(9),4)]
    torus_weights=[(a+c,b+2*c) for a,b,c in characters]
    assert [i for i,w in enumerate(torus_weights) if w==(0,0)]==FIXED
    # Independently compare the character formula with all chart Lie actions.
    for i,e in enumerate(E):
        for k,weight in zip((12,13,14),(characters[i][0],characters[i][1],-5*characters[i][2])):
            assert ec(P.lie_derivative(lie[k],e))==({i:F(weight)} if weight else {})
    assert {i:characters[i] for i in FIXED if characters[i]!=(0,0,0)}=={
        11:CHARACTER,21:CHARACTER,90:tuple(-a for a in CHARACTER)}

    raw={}
    for i,j in combinations_with_replacement(range(11),2):
        for key,c in P.sparse_column(P.linearized(E[FIXED[i]],E[FIXED[j]])).items():
            raw.setdefault(key,{})[(i,j)]=c*(F(1,2) if i==j else F(1))
    equation_span=L.Span();ordered=sorted(raw.items())
    for i,(_,row) in enumerate(ordered):equation_span.add(row,i)
    assert len(equation_span)==21
    assert all(not equation_span.solve(row)[0] for _,row in ordered)
    generators=[ordered[i][1] for i in equation_span.selected]
    x=S.symbols('x0:11');polys=[polynomial(row,x) for row in generators]
    u,v,w=S.symbols('u v w');parameters=(u,v,w)
    planes=three_planes(u,v,w)
    ideals=[];samples=[];plane_bases=[];first_data=None
    evaluation_variables=S.symbols('a b c d e')
    evaluation_point=dict(zip(evaluation_variables,K.POINT))
    chart_polynomial=lambda pp:sum(S.Rational(str(c))*S.prod(z**n for z,n in zip(evaluation_variables,m[:5]))
                                    for m,c in pp.items())
    linear_matrices=[S.Matrix([chart_polynomial(pp) for pp in lie[i][:5]]).jacobian(evaluation_variables)
                     for i in K.LINEAR_LIE_INDICES]
    upper=lambda matrix:S.Matrix([matrix[i,j] for i,j in combinations(range(5),2)])
    expected_evaluation_determinants=[587121937908498432000,-290555290613732474880000,
        -218217127560076800000,-195834284751716352000,-298437474723707171635200,
        3145492094330880000,-3705581346783232000,-16959913613634816000000]
    for number,row in enumerate(planes,1):
        substitutions=dict(zip(x,row))
        assert all(S.expand(f.subs(substitutions,simultaneous=True))==0 for f in polys)
        basis=[S.Matrix(row).diff(z) for z in parameters]
        assert S.Matrix.hstack(*basis).rank()==3
        plane_bases.append(basis)
        ideal=linear_ideal(basis,x);ideals.append(ideal)
        values={u:2,v:5,w:11}
        point={i:F(str(c.subs(values))) for i,c in zip(FIXED,row) if c.subs(values)}
        q=V.combine(point,E)
        assert not any(P.linearized(q,q))
        derivative_columns=[P.sparse_column(P.linearized(q,e)) for e in E]
        derivative,derivative_certificate=G.rank_witness(derivative_columns)
        orbits=[ec(P.lie_derivative(field,q)) for field in lie]
        gspan,gcertificate=G.rank_witness(orbits)
        hspan,hcertificate=G.rank_witness(orbits+[point])
        family_columns=[{i:F(str(c)) for i,c in zip(FIXED,column) if c} for column in basis]
        total,total_certificate=G.rank_witness(orbits+[point]+family_columns)
        assert (126-len(derivative),len(gspan),len(hspan),len(total))==(
            16 if number==1 else 15,13,14,15)
        expected_relations=[{13:F(1),12:F(-2)},{14:F(1),12:F(-5)}]
        assert gspan.relations==expected_relations
        chart_point=list(K.POINT)
        chart=S.Matrix(5,5,lambda i,j:S.Rational(str(
            P.evaluate(P.entry(q,i,j),chart_point+[0]))))
        assert chart.rank()==4
        four_minor=next((indices,chart.extract(indices,indices).det())
                        for indices in combinations(range(5),4)
                        if chart.extract(indices,indices).det())
        full_chart=R.chart_matrix(point,E,evaluation_variables)
        assert full_chart.subs(evaluation_point)==chart
        isotropy=S.Matrix.hstack(*[upper(matrix*chart+chart*matrix.T) for matrix in linear_matrices])
        evaluation=upper(full_chart).jacobian(evaluation_variables).subs(evaluation_point)
        evaluation_matrix=isotropy.row_join(evaluation)
        evaluation_columns=evaluation_matrix.rref()[1]
        assert evaluation_columns==tuple(range(10))
        evaluation_determinant=S.factor(evaluation_matrix[:,list(evaluation_columns)].det())
        assert evaluation_determinant==expected_evaluation_determinants[number-1]
        samples.append({
            'plane':number,'parameter_order':['u','v','w'],'parameters':['2','5','11'],
            'Euler_coefficients':encode(point),
            'full_tangent_G_H_family_dimensions':[126-len(derivative),len(gspan),len(hspan),len(total)],
            'full_Jacobi_rank':derivative_certificate,'G_orbit_rank':gcertificate,
            'H_orbit_rank':hcertificate,'H_and_family_rank':total_certificate,
            'G_stabilizer_Lie_relations':list(map(encode,gspan.relations)),
            'Poisson_rank_four_chart_point':chart_point,
            'Poisson_rank_four_minor_indices':list(four_minor[0]),
            'Poisson_rank_four_minor':str(four_minor[1]),
            'constant_evaluation_dominance':{
                'chart_point':chart_point,'linear_Lie_indices':K.LINEAR_LIE_INDICES,
                'full_10_by_12_matrix':matrix_encode(evaluation_matrix),
                'rank':10,'selected_columns':list(evaluation_columns),
                'nonzero_determinant':str(evaluation_determinant),
                'one_H_orbit_closure_contains_full_A10_uses_contraction_lemma':True,
            },
        })
        if number==1:
            first_data=(point,q,derivative_columns,derivative,orbits)

    # Identify the remaining eight reduced fixed components with the existing
    # maximal-torus Cartan-plus-ray A4. They are not counted again globally.
    cartan=[ec(P.wedge(lie[i],lie[j])) for i,j in [(12,13),(12,14),(13,14)]]
    t3_families=[]
    for ray in V.RAYS:
        ray_row={i:F(c) for i,c in zip([19,45,52,62,77],ray) if c}
        cols=[S.Matrix([S.Rational(str(c.get(i,0))) for i in FIXED]) for c in cartan+[ray_row]]
        assert S.Matrix.hstack(*cols).rank()==4
        ideal=linear_ideal(cols,x);ideals.append(ideal)
        gb=S.groebner(ideal,*x,order='grevlex',domain=S.QQ)
        assert all(gb.reduce(f)[1]==0 for f in polys)
        t3_families.append({'ray':ray,'linear_prime_generators':list(map(str,ideal))})
    # No primary-decomposition black box is needed. Intersect the sixteen
    # explicitly prime linear ideals, then verify I subset J subset sqrt(I).
    radical=ideal_intersection(ideals,x)
    full_gb=S.groebner(polys,*x,order='grevlex',domain=S.QQ)
    assert all(full_gb.reduce(f*f)[1]==0 for f in radical)
    # Incomparability makes all sixteen primes actual reduced components.
    prime_gbs=[S.groebner(p,*x,order='grevlex',domain=S.QQ) for p in ideals]
    for i in range(16):
        for j in range(16):
            if i!=j:assert any(prime_gbs[j].reduce(f)[1] for f in ideals[i])

    # Exact all-order fixed ideal near the generically doubled plane D1.
    # x0=a is a unit, so x0*x8 in I first removes x8 completely.
    assert full_gb.reduce(x[0]*x[8])[1]==0
    a,b=S.symbols('a b');neutral=[x[i] for i in [1,3,4,5,6,7,9,10]]
    substituted=[S.expand(f.subs({x[0]:a,x[2]:b,x[8]:0})) for f in polys]
    linear=[f for f in substituted if f and S.Poly(f,*neutral).total_degree()==1]
    quadratic=[f for f in substituted if f and S.Poly(f,*neutral).total_degree()==2]
    assert len(linear)+len(quadratic)==sum(bool(f) for f in substituted)
    A,B=S.linear_eq_to_matrix(linear,neutral)
    assert A.rank()==6 and B==S.zeros(A.rows,1)
    solution=list(S.linsolve((A,B),neutral))[0]
    expected=[x[10],(-3*a*x[9]+(4*a+4*b)*x[10])/(a-2*b),
              (-6*a*x[9]+(7*a+10*b)*x[10])/(a-2*b),-x[10],-x[10],
              (a*x[9]-(2*a+3*b)*x[10])/b,x[9],x[10]]
    assert all(S.cancel(left-right)==0 for left,right in zip(solution,expected))
    residual=[S.factor(f.subs(dict(zip(neutral,solution)),simultaneous=True)) for f in quadratic]
    scalar=2*a*(a+b)*(a+4*b)/(b*(a-2*b)**2)
    square=(x[9]-2*x[10])**2
    assert any(residual)
    assert all(S.cancel(f/scalar/square).is_Rational for f in residual)
    # A concrete six-by-six pivot proves this elimination in a neighborhood
    # of (a,b)=(2,5), not just over an abstract rational-function field.
    _,pivot_cols=A.subs({a:2,b:5}).rref()
    pivot_rows=A[:,list(pivot_cols)].T.subs({a:2,b:5}).rref()[1]
    pivot=S.factor(A.extract(pivot_rows,pivot_cols).det())
    assert pivot.subs({a:2,b:5})!=0 and scalar.subs({a:2,b:5})!=0

    point,q,derivative_columns,derivative,orbits=first_data
    image_nonzero=[i for i in derivative.selected if torus_weights[i]!=(0,0)]
    orbit_nonzero=[i for i,row in enumerate(orbits)
                   if row and any(torus_weights[j]!=(0,0) for j in row)]
    assert orbit_nonzero==list(range(12)) and len(image_nonzero)==103
    full_columns=[orbits[i] for i in orbit_nonzero]+[{i:F(1)} for i in FIXED+image_nonzero]
    full_split,full_split_certificate=G.rank_witness(full_columns)
    assert len(full_split)==126
    fixed_derivative,fixed_derivative_certificate=G.rank_witness([derivative_columns[i] for i in FIXED])
    assert len(fixed_derivative)==7
    # In each nonzero weight, all tangent directions are orbit directions.
    for weight in sorted(set(torus_weights)-{(0,0)}):
        space=[i for i,value in enumerate(torus_weights) if value==weight]
        image=L.rank([derivative_columns[i] for i in space])
        orbit=L.rank([{i:c for i,c in row.items() if i in space} for row in orbits])
        assert len(space)-image==orbit

    # Character lattice and all normalizer cosets. The radical/shear weights
    # are included, so this checks the full nonreductive automorphism group.
    roots=[(2,0,0),(-2,0,0),(0,2,0),(0,-2,0),
           (1,1,0),(1,-1,0),(-1,1,0),(-1,-1,0),
           (1,0,1),(-1,0,1),(0,1,1),(0,-1,1)]
    restrictions=[(aa+cc,bb+2*cc) for aa,bb,cc in roots]
    assert all(r!=(0,0) for r in restrictions)
    assert sum(CHARACTER)%2==0
    weyl=[];preserving=[]
    comparison={str(v):[] for v in [(1,1,2),(0,0,2)]}
    for permutation in [(0,1),(1,0)]:
        for signs in [(-1,-1),(-1,1),(1,-1),(1,1)]:
            image=[0,0,CHARACTER[2]]
            for i in range(2):image[permutation[i]]=signs[i]*CHARACTER[i]
            item={'permutation':list(permutation),'signs':list(signs),'character_image':image}
            weyl.append(item)
            if image==list(CHARACTER) or image==[-c for c in CHARACTER]:preserving.append(item)
            for old in [(1,1,2),(0,0,2)]:
                if S.Matrix([image,old]).rank()==1:comparison[str(old)].append(item)
    assert len(preserving)==1 and preserving[0]['permutation']==[0,1] and preserving[0]['signs']==[1,1]
    assert not any(comparison.values())
    # Every family is separately preserved by T3 and by Poisson scaling.
    scale=S.Symbol('scale',nonzero=True)
    for row,basis,ideal in zip(planes,plane_bases,ideals):
        transformed=[c*scale**characters[i][0] for i,c in zip(FIXED,row)]
        assert all(S.expand(f.subs(dict(zip(x,transformed)),simultaneous=True))==0 for f in ideal)
        assert any(c for i,c in zip(FIXED,row) if characters[i]==(0,0,0))
        assert any(c for i,c in zip(FIXED,row) if characters[i]!= (0,0,0))

    # A direct intrinsic curve in D6 used by the F-positive local verifier.
    t=S.Symbol('t');standard_curve=[S.expand(c.subs({u:-2,v:t,w:-1})) for c in planes[5]]
    assert standard_curve==list(map(S.sympify,[4,-1,-2,-2-2*t,1-2*t,1,1,-1-2*t,0,t,-1]))
    sources=['verify_fivefold_skew_torus.py','verify_fivefold_ef_global.py',
             'verify_fivefold_cubic_obstructions.py','verify_fivefold_constant_strata.py',
             'verify_fivefold_constant_core.py','verify_fivefold_rho_leaves.py',
             'verify_intrinsic_fivefold.py','verify_mixed_pj_seventh_local.py','polyvectors.py']
    return {
        'date':'2026-12-08','version':'v0.42','field':'Q',
        'torus_kernel_character_cover_lattice':list(CHARACTER),
        'torus_character_descends_through_common_mu2':True,'torus_connected_dimension':2,
        'all_Euler_maximal_torus_characters':list(map(list,characters)),
        'all_Euler_skew_torus_weights':list(map(list,torus_weights)),
        'weights_independently_checked_against_all_Cartan_chart_actions':True,
        'fixed_Euler_indices':FIXED,'fixed_space_dimension':11,
        'nonzero_full_Jacobi_coefficient_rows':len(ordered),
        'independent_full_fixed_quadrics':21,
        'fixed_variables':list(map(str,x)),'fixed_quadrics':list(map(str,polys)),
        'fixed_quadrics_encoded':list(map(encode,generators)),
        'three_plane_parameter_order':['u','v','w'],
        'three_planes_in_fixed_Euler_order':[list(map(str,row)) for row in planes],
        'three_plane_linear_prime_generators':[list(map(str,p)) for p in ideals[:8]],
        'all_three_planes_full_Jacobi_zero':True,
        'known_maximal_torus_four_planes':t3_families,
        'reduced_fixed_components_dimensions':[3]*8+[4]*8,
        'exact_radical_intersection_lex_generators':list(map(str,radical)),
        'each_radical_generator_square_in_full_fixed_ideal':True,
        'sixteen_linear_primes_pairwise_incomparable':True,
        'samples':samples,
        'double_plane_number':1,
        'double_plane_elimination_variables':list(map(str,neutral)),
        'double_plane_elimination_solution':list(map(str,solution)),
        'double_plane_elimination_pivot':str(pivot),
        'double_plane_elimination_pivot_rows':list(pivot_rows),
        'double_plane_elimination_pivot_columns':list(pivot_cols),
        'double_plane_exact_residual_scalar':str(scalar),
        'double_plane_exact_residual_square':str(square),
        'double_plane_local_fixed_completion':'C[[a,b,z,y]]/(y^2)',
        'double_plane_fixed_Jacobi_rank':fixed_derivative_certificate,
        'double_plane_nonzero_weight_orbit_indices':orbit_nonzero,
        'double_plane_nonzero_weight_image_indices':image_nonzero,
        'double_plane_full_equivariant_split_rank':full_split_certificate,
        'double_plane_no_nonzero_weight_normal_tangents':True,
        'double_plane_entire_completion_uses_equivariant_implicit_function_proof':'C[[s1,...,s15,y]]/(y^2)',
        'all_twelve_nonzero_Lie_weights_restricted':list(map(list,restrictions)),
        'full_centralizer':'T3','all_Weyl_character_images':weyl,
        'full_normalizer_cosets':preserving,'full_normalizer':'T3',
        'all_eight_three_planes_individually_normalizer_and_scaling_invariant':True,
        'old_two_torus_characters_not_Weyl_conjugate':[[1,1,2],[0,0,2]],
        'full_generic_G_stabilizer':'ker(a*b^2/rho)',
        'full_generic_H_stabilizer':'ker(a*b^2/rho)',
        'global_component_dimension':15,'new_pairwise_distinct_global_components':8,
        'generic_multiplicities':[2,1,1,1,1,1,1,1],
        'all_eight_components_generic_Poisson_rank':4,
        'all_eight_components_contain_full_A10':True,
        'all_eight_components_contain_Q000':True,
        'F_positive_third_component_alias':'C^{F,T}_{15}=C^{*,6}_{15}',
        'F_positive_standard_curve_in_plane_6':list(map(str,standard_curve)),
        'old_maximal_torus_four_planes_not_recounted':True,
        'global_component_lower_bound':33,
        'global_dimensions_multiset':{'21':1,'17':2,'16':5,'15':25},
        'known_rank_four_components_through_Q000':32,
        'known_components_containing_full_A10':26,
        'full_global_exhaustiveness_asserted':False,
        'full_fixed_primary_structure_on_special_boundaries_asserted':False,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources},
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: eight new skew-torus components, seven smooth and one doubled; full fixed ideal and normalizer; 33 components.')
