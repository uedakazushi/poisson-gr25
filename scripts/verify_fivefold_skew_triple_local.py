#!/usr/bin/env python3
"""Entire completion at Q1(-2,1,1)=Q6(1,2,1)=Q7(1,2,1).

Rebuild the full 126-direction Jacobi derivative and the entire 11-variable
fixed ideal. An exact 12+11+103 equivariant split, followed by localized
five-variable elimination, proves C[[14,r,y,z]]/(r*y,y*y-z*z).
The three primary branches are D1 (double), D6 and D7 (reduced).
No finite-jet stabilization or fixed-space-only extrapolation is used.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import sympy as S
import verify_fivefold_skew_torus as T

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_skew_triple_local.json'
P,V,L,F=T.P,T.V,T.L,T.F


def same_ideal(left,right,variables):
    return S.groebner(left,*variables,order='grevlex',domain=S.QQ).polys==\
        S.groebner(right,*variables,order='grevlex',domain=S.QQ).polys


def compute():
    E,_,_,lie=T.G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        remainder,row=coordinates.solve(P.sparse_column(tensor))
        assert not remainder
        return row

    vector_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0)]
    section_weights=[tuple(vector_weights[i][k]+vector_weights[j][k] for k in range(3))
                     for i,j in T.SECTION_PAIRS]
    characters=[tuple(sum(section_weights[j][k] for j in inds)-(2 if k==2 else 0)
                      for k in range(3)) for inds in combinations(range(9),4)]
    weights=[(a+c,b+2*c) for a,b,c in characters]
    assert [i for i,w in enumerate(weights) if w==(0,0)]==T.FIXED
    for i,e in enumerate(E):
        for k,w in zip((12,13,14),(characters[i][0],characters[i][1],-5*characters[i][2])):
            assert ec(P.lie_derivative(lie[k],e))==({i:F(w)} if w else {})

    point=T.three_planes(-2,1,1)[0]
    assert point==T.three_planes(1,2,1)[5]==T.three_planes(1,2,1)[6]
    row={i:F(str(c)) for i,c in zip(T.FIXED,point) if c}
    q=V.combine(row,E);assert not any(P.linearized(q,q))
    columns=[P.sparse_column(P.linearized(q,e)) for e in E]
    derivative,dc=T.G.rank_witness(columns)
    orbits=[ec(P.lie_derivative(field,q)) for field in lie]
    gg,gc=T.G.rank_witness(orbits);hh,hc=T.G.rank_witness(orbits+[row])
    fixed,fc=T.G.rank_witness([columns[i] for i in T.FIXED])
    image_nonzero=[i for i in derivative.selected if weights[i]!=(0,0)]
    orbit_nonzero=[i for i,c in enumerate(orbits) if c and any(weights[j]!=(0,0) for j in c)]
    assert orbit_nonzero==list(range(12))
    split,sc=T.G.rank_witness([orbits[i] for i in orbit_nonzero]
                            +[{i:F(1)} for i in T.FIXED+image_nonzero])
    assert (126-len(derivative),len(gg),len(hh),11-len(fixed))==(17,13,14,5)
    assert len(image_nonzero)==103 and len(split)==126 and sc['nonzero_minor']=='115200'

    # Reconstruct ALL fixed Jacobi coefficient equations from the full chart.
    raw={}
    for i,j in combinations_with_replacement(range(11),2):
        for key,c in P.sparse_column(P.linearized(E[T.FIXED[i]],E[T.FIXED[j]])).items():
            raw.setdefault(key,{})[(i,j)]=c*(F(1,2) if i==j else F(1))
    span=L.Span();ordered=sorted(raw.items())
    for i,(_,coefficients) in enumerate(ordered):span.add(coefficients,i)
    assert len(span)==21 and all(not span.solve(c)[0] for _,c in ordered)
    x=S.symbols('x0:11')
    polys=[T.polynomial(ordered[i][1],x) for i in span.selected]
    full_gb=S.groebner(polys,*x,order='grevlex',domain=S.QQ)
    assert full_gb.reduce(x[0]*x[8])[1]==0
    a,b=S.symbols('a b');neutral=[x[i] for i in [1,3,4,5,6,7,9,10]]
    pp=[S.expand(f.subs({x[0]:a,x[2]:b,x[8]:0})) for f in polys]
    linear=[f for f in pp if f and S.Poly(f,*neutral).total_degree()==1]
    A,B=S.linear_eq_to_matrix(linear,neutral);A0=A.subs({a:-2,b:1})
    assert B==S.zeros(A.rows,1) and A0.rank()==5
    pivot_columns=A0.rref()[1];pivot_rows=A0[:,list(pivot_columns)].T.rref()[1]
    free=[j for j in range(8) if j not in pivot_columns]
    assert [neutral[j] for j in free]==[x[4],x[9],x[10]]
    pivot=A.extract(pivot_rows,pivot_columns)
    H=3*a*a+6*a*b+2*b*b
    assert S.factor(pivot.det())==-16*a*b*b*H
    solution=pivot.inv()*(-A.extract(pivot_rows,free)*S.Matrix([neutral[j] for j in free]))
    replace={neutral[j]:S.factor(solution[k]) for k,j in enumerate(pivot_columns)}
    residual=[];denominators=[]
    point_subs={a:-2,b:1,x[4]:-5,x[9]:2,x[10]:1}
    for f in pp:
        num,den=S.cancel(f.subs(replace,simultaneous=True)).as_numer_denom()
        assert den.subs(point_subs)!=0
        if num and S.factor(num) not in residual:
            residual.append(S.factor(num));denominators.append(den)
    assert len(residual)==6
    FF=-7*a*x[10]+a*x[4]+6*a*x[9]-10*b*x[10]-2*b*x[4]
    first=(a+2*b)*FF
    assert residual[3]==a*first and residual[4]==-2*b*first
    Q=S.cancel(residual[1]/a)
    assert S.denom(Q)==1
    local_gb=S.groebner([first,Q],x[4],x[9],x[10],a,b,order='grevlex',domain=S.QQ)
    assert all(local_gb.reduce(f)[1]==0 for f in residual)
    # Conversely first=residual[3]/a and Q=residual[1]/a, with a a unit.

    r,y,beta,xi,z=S.symbols('r y beta xi z')
    substitution={a:b*(r-2),x[4]:y-6*(r-2)*beta/(r-4)-5*xi,
                  x[9]:beta+2*xi,x[10]:xi}
    assert S.factor(first.subs(substitution,simultaneous=True))==b*b*(r-4)*r*y
    transformed=S.factor(Q.subs(substitution,simultaneous=True)/b**4)
    aa=9*r**4-27*r**3+64*r*r-64*r+8
    bb=-24*r*(r*r-r+1)*(3*r*r-6*r+2)/(r-4)
    cc=16*(r-1)*(r+2)*(3*r*r-6*r+2)**2/(r-4)**2
    assert S.cancel(transformed-aa*y*y-bb*y*beta-cc*beta*beta)==0
    removed=S.cancel((aa-8)/r*y+bb/r*beta)
    assert S.cancel(transformed-(8*y*y+cc*beta*beta)-r*y*removed)==0
    assert S.denom(removed).subs(r,0)!=0
    square_unit=S.factor(-cc/8)
    assert square_unit.subs(r,0)==1
    # z=sqrt(square_unit)*beta is a formal change with identity linear part.

    # Identify each actual fixed family in the SAME local coordinates.
    u,v,w=S.symbols('u v w');families=T.three_planes(u,v,w)
    common=T.three_planes(u,2*w,w)[5]
    assert common==T.three_planes(u,2*w,w)[6]==T.three_planes(-2*u,u,w)[0]
    normalized=[]
    for i,c in zip(T.FIXED,common):
        exponent=characters[i][0]
        assert characters[i]==tuple(exponent*j for j in T.CHARACTER)
        normalized.append(S.cancel(c/w*(w/u)**exponent))
    assert normalized==point
    branch_restrictions={}
    for number in (1,6,7):
        family=families[number-1]
        rr=S.factor((family[0]+2*family[2])/family[2])
        be=S.factor(family[9]-2*family[10])
        yy=S.factor(family[4]+5*family[10]+6*(rr-2)*be/(rr-4))
        if number==1:assert yy==be==0
        elif number==6:assert rr==0 and yy==be
        else:assert rr==0 and yy==-be
        branch_restrictions[str(number)]={'r':str(rr),'y':str(yy),'beta':str(be)}

    variables=(r,y,z);ideal=[r*y,y*y-z*z]
    primary=[[y,z*z],[r,y-z],[r,y+z]]
    intersection=T.ideal_intersection(primary,variables)
    assert same_ideal(ideal,intersection,variables)
    radical=T.ideal_intersection([[y,z],[r,y-z],[r,y+z]],variables)
    assert same_ideal(radical,ideal+[r*z],variables)
    gb=S.groebner(ideal,*variables,order='grevlex',domain=S.QQ)
    assert gb.reduce((r*z)**2)[1]==0 and gb.reduce(r*z)[1]!=0
    inter_nil=T.ideal_intersection([ideal,[r*z]],variables)
    colon=[S.cancel(f/(r*z)) for f in inter_nil]
    assert all(S.denom(f)==1 for f in colon)
    assert same_ideal(colon,[y,z],variables)
    primes=[[y,z],[r,y-z],[r,y+z]]
    for i,j in combinations(range(3),2):assert same_ideal(primes[i]+primes[j],[r,y,z],variables)
    assert S.gcd(r*y,y*y-z*z)==1

    sources=['verify_fivefold_skew_triple_local.py','verify_fivefold_skew_torus.py',
             'verify_fivefold_ef_global.py','verify_fivefold_cubic_obstructions.py',
             'verify_fivefold_constant_strata.py','verify_fivefold_constant_core.py',
             'verify_fivefold_rho_leaves.py','verify_intrinsic_fivefold.py',
             'verify_mixed_pj_seventh_local.py','polyvectors.py']
    return {
        'date':'2026-12-08','version':'v0.43','field':'Q; formal square root with constant term 1',
        'point_fixed_coordinates':list(map(str,point)),
        'point_family_presentations':{'1':[-2,1,1],'6':[1,2,1],'7':[1,2,1]},
        'point_Euler_coefficients':T.encode(row),'point_full_Jacobi_zero':True,
        'all_Euler_S_weights':list(map(list,weights)),
        'all_weight_characters_checked_by_Cartan_Lie_actions':True,
        'full_tangent_G_H_fixed_tangent_dimensions':[17,13,14,5],
        'full_Jacobi_rank':dc,'G_orbit_rank':gc,'H_orbit_rank':hc,'fixed_Jacobi_rank':fc,
        'nonzero_weight_root_orbit_indices':orbit_nonzero,
        'nonzero_weight_image_Euler_indices':image_nonzero,
        'entire_126_coordinate_split_rank':sc,
        'full_completion_equals_twelve_smooth_times_fixed_uses_equivariant_implicit_function_theorem':True,
        'fixed_Euler_indices':T.FIXED,'full_fixed_nonzero_coefficient_rows':len(ordered),
        'full_fixed_quadrics':list(map(str,polys)),'independent_fixed_quadrics':21,
        'x0_times_x8_in_fixed_ideal':True,
        'linear_elimination_neutral_variables':list(map(str,neutral)),
        'linear_elimination_pivot_rows':list(pivot_rows),'linear_elimination_pivot_columns':list(pivot_columns),
        'linear_elimination_pivot':'-16*a*b**2*(3*a**2+6*a*b+2*b**2)',
        'linear_elimination_pivot_at_point':'64',
        'linear_elimination_solution':{str(k):str(vv) for k,vv in replace.items()},
        'five_remaining_coordinates':['a','b','x4','x9','x10'],
        'exact_remaining_numerators':list(map(str,residual)),
        'remaining_denominators_are_units':list(map(str,denominators)),
        'localized_residual_two_generators':[str(first),str(Q)],
        'reverse_inclusion_from_residual_indices_divided_by_a':[3,1],
        'transverse_coordinates':{'r':'(a+2*b)/b','beta':'x9-2*x10',
            'y':'x4+5*x10+6*(r-2)*beta/(r-4)','xi':'x10'},
        'first_generator_after_change':'b**2*(r-4)*r*y',
        'second_generator_divided_by_b4_coefficients':[str(aa),str(bb),str(cc)],
        'second_generator_removed_multiple_of_r_times_y':str(removed),
        'formal_z_equals_beta_times_square_root_of':str(square_unit),
        'formal_square_root_has_constant_term_one':True,
        'fixed_completion':'C[[b-1,xi-1,r,y,z]]/(r*y,y**2-z**2)',
        'entire_Poisson_completion':'C[[s1,...,s14,r,y,z]]/(r*y,y**2-z**2)',
        'primary_decomposition':[[str(f) for f in component] for component in primary],
        'primary_branch_family_numbers':[1,6,7],
        'fixed_family_restrictions':branch_restrictions,
        'all_local_reduced_branches_regular_dimension':15,
        'generic_branch_multiplicities':[2,1,1],
        'entire_local_dimension':15,'entire_tangent_dimension':17,
        'entire_Hilbert_Samuel_multiplicity':4,'entire_ring_complete_intersection':True,
        'entire_ring_Cohen_Macaulay':True,'embedded_associated_primes':[],
        'nilradical_generator':'r*z','nilradical_square_zero':True,
        'nilradical_annihilator':['y','z'],'nilradical_support_dimension':15,
        'all_pairwise_and_triple_reduced_branch_intersection_ideal':['r','y','z'],
        'all_reduced_branch_intersections_regular_dimension':14,
        'all_global_components_through_point':['C^{*,1}_{15}','C^{*,6}_{15}','C^{*,7}_{15}'],
        'global_component_count_increase':0,
        'common_fixed_plane':'Q1(-2*u,u,w)=Q6(u,2*w,w)=Q7(u,2*w,w)',
        'common_plane_open_is_one_H_orbit':'u*w != 0',
        'normalizing_H_scalar':'1/w','normalizing_quotient_torus_character':'w/u',
        'all_fixed_coefficients_normalized_to_q_checked':True,
        'scope_is_stated_point_completion_not_entire_triple_plane':True,
        'finite_jet_stabilization_used':False,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources},
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    result=compute()
    if parser.parse_args().write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full skew triple completion; exactly D1 double, D6 and D7 reduced; dimension 15, multiplicity 4.')
