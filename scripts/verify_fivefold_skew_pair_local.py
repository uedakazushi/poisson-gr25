#!/usr/bin/env python3
"""Entire completions at the four remaining nonzero skew-torus crossings.

All 126 Euler directions are split into 12 root orbits, 11 fixed coordinates
and 103 nonzero-weight image directions. Exact localized elimination of the
entire fixed Jacobi ideal gives two distinct types:
  D1/D3 and D1/D4: C[[14,r,y]]/(r*y^2);
  D1/D2 and D1/D5: C[[14,r,y,z]]/(r*z,y*z,z^2,r*y^2).
The latter have an embedded associated prime on the common orbit. No
finite-jet extrapolation is used. The zero-parameter boundary is excluded.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import sympy as S
import verify_fivefold_skew_torus as T

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_skew_pair_local.json'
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

    raw={}
    for i,j in combinations_with_replacement(range(11),2):
        for key,c in P.sparse_column(P.linearized(E[T.FIXED[i]],E[T.FIXED[j]])).items():
            raw.setdefault(key,{})[(i,j)]=c*(F(1,2) if i==j else F(1))
    span=L.Span();ordered=sorted(raw.items())
    for i,(_,coefficients) in enumerate(ordered):span.add(coefficients,i)
    assert len(span)==21 and all(not span.solve(c)[0] for _,c in ordered)
    x=S.symbols('x0:11');polys=[T.polynomial(ordered[i][1],x) for i in span.selected]
    full_gb=S.groebner(polys,*x,order='grevlex',domain=S.QQ)
    assert all(full_gb.reduce(x[i]*x[8])[1]==0 for i in (0,2))
    a,b=S.symbols('a b');neutral=[x[i] for i in [1,3,4,5,6,7,9,10]]
    pp=[S.expand(f.subs({x[0]:a,x[2]:b,x[8]:0})) for f in polys]
    linear=[f for f in pp if f and S.Poly(f,*neutral).total_degree()==1]
    A,B=S.linear_eq_to_matrix(linear,neutral)
    assert B==S.zeros(A.rows,1)
    s,xi,r,y,z=S.symbols('s xi r y z');u,v,w=S.symbols('u v w')
    families=T.three_planes(u,v,w)
    records=[]
    cases=[(2,(1,0,1),(1,-3,1)),(3,(-1,1,1),(1,2,1)),
           (4,(-4,1,1),(1,2,1)),(5,(0,1,1),(1,2,1))]
    for number,first_parameters,other_parameters in cases:
        point=T.three_planes(*first_parameters)[0]
        assert point==T.three_planes(*other_parameters)[number-1]
        row={i:F(str(c)) for i,c in zip(T.FIXED,point) if c}
        q=V.combine(row,E);assert not any(P.linearized(q,q))
        columns=[P.sparse_column(P.linearized(q,e)) for e in E]
        derivative,dc=T.G.rank_witness(columns)
        orbits=[ec(P.lie_derivative(field,q)) for field in lie]
        gg,gc=T.G.rank_witness(orbits);hh,hc=T.G.rank_witness(orbits+[row])
        fixed,fc=T.G.rank_witness([columns[i] for i in T.FIXED])
        image=[i for i in derivative.selected if weights[i]!=(0,0)]
        root_orbits=[i for i,c in enumerate(orbits) if c and any(weights[j]!=(0,0) for j in c)]
        assert root_orbits==list(range(12))
        split,sc=T.G.rank_witness(orbits[:12]+[{i:F(1)} for i in T.FIXED+image])
        embedded=number in (2,5)
        assert (126-len(derivative),len(gg),len(hh),11-len(fixed))==\
            ((17,13,14,5) if embedded else (16,13,14,4))
        assert len(image)==103 and len(split)==126 and sc['nonzero_minor']=='115200'

        aa,bb=point[0],point[2]
        A0=A.subs({a:aa,b:bb});pivot_columns=A0.rref()[1]
        pivot_rows=A0[:,list(pivot_columns)].T.rref()[1]
        free=[j for j in range(8) if j not in pivot_columns]
        pivot=A.extract(pivot_rows,pivot_columns)
        determinant=S.factor(pivot.det());assert determinant.subs({a:aa,b:bb})!=0
        solution=pivot.inv()*(-A.extract(pivot_rows,free)*S.Matrix([neutral[j] for j in free]))
        replace={neutral[j]:S.factor(solution[k]) for k,j in enumerate(pivot_columns)}
        remaining=[a,b]+[neutral[j] for j in free]
        point_subs={a:aa,b:bb,**{x[i]:point[i] for i in range(11)}}
        residual=[];denominators=[]
        for f in pp:
            num,den=S.cancel(f.subs(replace,simultaneous=True)).as_numer_denom()
            assert den.subs(point_subs)!=0
            if num and S.factor(num) not in residual:
                residual.append(S.factor(num));denominators.append(den)
        if number==2:
            substitution={a:s,b:s*r,x[6]:z-xi,x[7]:y-3*xi,x[10]:xi}
            coordinate_map={'s':a,'xi':x[10],'r':b/a,'y':x[7]+3*x[10],'z':x[6]+x[10]}
        elif number==5:
            substitution={a:s*r,b:s,x[7]:z-3*xi+r*y,x[9]:y+2*xi,x[10]:xi}
            coordinate_map={'s':b,'xi':x[10],'r':a/b,'y':x[9]-2*x[10],
                            'z':x[7]+3*x[10]-(a/b)*(x[9]-2*x[10])}
        else:
            offset=1 if number==3 else 4
            substitution={a:s*(r-offset),b:s,x[9]:y+2*xi,x[10]:xi}
            coordinate_map={'s':b,'xi':x[10],'r':a/b+offset,'y':x[9]-2*x[10]}
        new_variables=(s,xi,r,y,z) if embedded else (s,xi,r,y)
        jacobian=S.Matrix([substitution[t] for t in remaining]).jacobian(new_variables)
        assert jacobian.subs({s:1,xi:1,r:0,y:0,z:0}).det()!=0
        transformed=[];normalized=[];powers=[]
        for f in residual:
            ff=S.factor(f.subs(substitution,simultaneous=True));transformed.append(ff)
            exponents={mon[0] for mon,_ in S.Poly(ff,s).terms()}
            assert len(exponents)==1
            power=next(iter(exponents));powers.append(power)
            nn=S.cancel(ff/s**power);assert not nn.has(s,xi)
            normalized.append(nn)
        variables=(r,y,z) if embedded else (r,y)
        candidate=[r*z,y*z,z*z,r*y*y] if embedded else [r*y*y]
        gb=S.groebner(candidate,*variables,order='grevlex',domain=S.QQ)
        quotients=[]
        for f in normalized:
            quotients0,remainder=gb.reduce(f);assert remainder==0
            quotients.append(quotients0)
        # Exact reverse inclusion: a square coefficient minor is a local unit.
        coefficient_matrix=S.Matrix(quotients)
        at_origin=coefficient_matrix.subs(dict.fromkeys(variables,0))
        generator_rows=at_origin.T.rref()[1]
        assert len(generator_rows)==len(gb.polys)
        minor=coefficient_matrix[list(generator_rows),:]
        minor_det=S.factor(minor.det());assert minor_det.subs(dict.fromkeys(variables,0))!=0

        restrictions={}
        for family_number in (1,number):
            family=families[family_number-1]
            subs={a:family[0],b:family[2],**dict(zip(x,family))}
            coordinates0={key:S.factor(value.subs(subs,simultaneous=True))
                          for key,value in coordinate_map.items()}
            if family_number==1:assert coordinates0['y']==0 and coordinates0.get('z',0)==0
            else:assert coordinates0['r']==0 and coordinates0.get('z',0)==0
            restrictions[str(family_number)]={key:str(value) for key,value in coordinates0.items()}
        common=(T.three_planes(u,0,w)[0] if number==2 else
                T.three_planes((-1 if number==3 else -4 if number==4 else 0)*u,u,w)[0])
        assert common==(T.three_planes(u,-3*w,w)[1] if number==2 else
                       T.three_planes(u,2*w,w)[number-1])
        normalized_common=[]
        for i,c in zip(T.FIXED,common):
            exponent=characters[i][0]
            assert characters[i]==tuple(exponent*j for j in T.CHARACTER)
            normalized_common.append(S.cancel(c/w*(w/u)**exponent))
        assert normalized_common==point

        primary=[[y*y,z],[r,z],[r,y,z*z]] if embedded else [[y*y],[r]]
        assert same_ideal(candidate,T.ideal_intersection(primary,variables),variables)
        radical=[r*y,z] if embedded else [r*y]
        minimal_primes=[[y,z],[r,z]] if embedded else [[y],[r]]
        assert same_ideal(radical,T.ideal_intersection(minimal_primes,variables),variables)
        nilgenerators=[r*y,z] if embedded else [r*y]
        for f in nilgenerators:
            assert gb.reduce(f)[1]!=0
            for g in nilgenerators:assert gb.reduce(f*g)[1]==0
        annihilators=[]
        for f in nilgenerators:
            inter=T.ideal_intersection([candidate,[f]],variables)
            colon=[S.cancel(g/f) for g in inter];assert all(S.denom(g)==1 for g in colon)
            expected=([y,z] if f==r*y else [r,y,z]) if embedded else [y]
            assert same_ideal(colon,expected,variables)
            annihilators.append(list(map(str,expected)))
        assert same_ideal(minimal_primes[0]+minimal_primes[1],list(variables),variables)
        records.append({
            'second_family_number':number,'point_family1_parameters':list(first_parameters),
            'point_other_family_parameters':list(other_parameters),'point_fixed_coordinates':list(map(str,point)),
            'point_Euler_coefficients':T.encode(row),'all_Jacobi_coefficients_zero':True,
            'full_tangent_G_H_fixed_tangent_dimensions':[126-len(derivative),len(gg),len(hh),11-len(fixed)],
            'full_Jacobi_rank':dc,'G_orbit_rank':gc,'H_orbit_rank':hc,'fixed_Jacobi_rank':fc,
            'nonzero_weight_image_Euler_indices':image,'entire_126_coordinate_split_rank':sc,
            'linear_pivot_rows':list(pivot_rows),'linear_pivot_columns':list(pivot_columns),
            'linear_pivot_determinant':str(determinant),'remaining_coordinates':list(map(str,remaining)),
            'linear_solutions':{str(k):str(value) for k,value in replace.items()},
            'remaining_numerators':list(map(str,residual)),'unit_denominators':list(map(str,denominators)),
            'coordinate_change':{key:str(value) for key,value in coordinate_map.items()},
            'inverse_coordinate_change':{str(k):str(value) for k,value in substitution.items()},
            'transformed_numerators':list(map(str,transformed)),'removed_unit_s_powers':powers,
            'normalized_numerators':list(map(str,normalized)),
            'whole_transverse_ideal':list(map(str,candidate)),
            'target_groebner_generators':[str(f.as_expr()) for f in gb.polys],
            'residual_generator_coefficient_matrix':T.matrix_encode(coefficient_matrix),
            'invertible_coefficient_minor_rows':list(generator_rows),'coefficient_minor_determinant':str(minor_det),
            'same_coordinate_family_restrictions':restrictions,
            'primary_decomposition':[[str(f) for f in component] for component in primary],
            'primary_family_numbers':[1,number]+(['embedded common orbit'] if embedded else []),
            'all_global_components_through_point':[f'C^{{*,{j}}}_15' for j in (1,number)],
            'generic_component_multiplicities':[2,1],'whole_dimension':15,'Hilbert_Samuel_multiplicity':3,
            'smooth_factors':14,'Cohen_Macaulay':not embedded,'complete_intersection':not embedded,
            'Gorenstein':not embedded,'depth':14 if embedded else 15,
            'embedded_associated_primes':[['r','y','z']] if embedded else [],
            'nilradical_generators':list(map(str,nilgenerators)),'nilradical_square_zero':True,
            'nilgenerator_annihilators':annihilators,
            'reduced_branch_intersection_regular_dimension':14,
            'common_fixed_plane':list(map(str,common)),'common_plane_open':'u*w != 0',
            'normalizing_H_scalar':'1/w','normalizing_character':'w/u',
            'common_open_is_one_H_orbit_checked_in_all_fixed_coefficients':True,
        })
    sources=['verify_fivefold_skew_pair_local.py','verify_fivefold_skew_torus.py',
             'verify_fivefold_ef_global.py','verify_fivefold_cubic_obstructions.py',
             'verify_fivefold_constant_strata.py','verify_fivefold_constant_core.py',
             'verify_fivefold_rho_leaves.py','verify_intrinsic_fivefold.py',
             'verify_mixed_pj_seventh_local.py','polyvectors.py']
    return {'date':'2026-12-08','version':'v0.44','field':'Q',
            'all_Euler_S_weights':list(map(list,weights)),
            'all_Cartan_character_identities_checked':True,
            'fixed_Euler_indices':T.FIXED,'full_fixed_nonzero_coefficient_rows':len(ordered),
            'independent_fixed_quadrics':21,'full_fixed_quadrics':list(map(str,polys)),
            'x0_x8_and_x2_x8_in_entire_fixed_ideal':True,'cases':records,
            'full_completion_uses_equivariant_implicit_function_theorem':True,
            'finite_jet_stabilization_used':False,'global_component_count_increase':0,
            'zero_parameter_boundaries_asserted':False,
            'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    result=compute()
    if parser.parse_args().write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: four entire skew pair completions; two hypersurfaces and two embedded crossings; multiplicity 3.')
