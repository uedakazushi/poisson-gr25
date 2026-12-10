#!/usr/bin/env python3
"""Full local nodes on the S1/S2 and old-S/S2 nonzero intersection orbits.

2026-12-10 / v0.57. Rebuild all39 fixed Jacobi quadrics and all126 tangent
directions. Exact successive elimination with unit pivots proves both
localized fixed ideals in both directions. A full11+16+99 equivariant
splitting upgrades each exact fixed node to the entire Poisson completion.
Actual normalizer/scalar identities cover every point in the stated open
intersection strata. No Singular, finite-jet extrapolation, or scratch input.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_s_fixed_decomposition as FIX
import verify_fivefold_s_torus_moduli as MOD

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s_pair_local.json'
B,P,V,L,F,A=FIX.B,FIX.P,FIX.V,FIX.L,FIX.F,FIX.A
X=FIX.X
a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p=X


def localized_unit(value,factors):
    numerator,denominator=S.fraction(S.factor(value))
    assert numerator!=0
    for expression in (numerator,denominator):
        for factor,_ in S.factor_list(expression)[1]:
            assert any(S.cancel(factor/q).is_Rational for q in factors),(value,factor)


def eliminate(equations,tag):
    if tag=='S1_S2':
        specs=[(c,[(14,1)]),(a,[(38,1)]),(b,[(37,1)]),(g,[(25,1)]),
               (h,[(20,1)]),(f,[(29,1)]),(p,[(8,1)]),(m,[(9,1)]),
               (k,[(32,1)]),(l,[(10,1)]),(n,[(12,1)])]
        factors=(i,j);localizer=i*j
        residual=(i*i-j*j)*(4*i*i*o+j*(d+e)**2)
        expected={a:0,b:0,c:-i,f:i*o/j,g:0,h:0,l:e,m:-d,p:i*o/j,
           k:(3*(d-e)+(d+e)*j/i)/2,n:(3*(d-e)-(d+e)*j/i)/2}
        expected_nonzero={7:S.Rational(1,4)/(i*i*j)}
    else:
        assert tag=='old_S2'
        specs=[(c,[(14,1)]),(a,[(13,1),(12,-1)]),(b,[(11,1)]),
               (g,[(25,1)]),(h,[(20,1)]),(d,[(9,1)]),(l,[(10,1)]),
               (e,[(32,1)]),(f,[(29,1)]),(p,[(8,1)]),(o,[(7,1)])]
        factors=(j,i-j,i+j);localizer=j*(j-i)*(j+i)
        residual=i*(j*(k+n+6*m)+3*i*(k-n))
        ell=m+i*(k-n)/j
        oo=j*(ell+2*m+k)*(ell+2*m+n)/(j*j-i*i)
        expected={a:0,b:0,c:-i,d:-m,e:ell,f:i*oo/j,g:0,h:0,l:ell,o:oo,p:i*oo/j}
        expected_nonzero={12:1/j,13:1/j}
    solution={};steps=[]
    for variable,combination in specs:
        equation=sum(co*equations[idx] for idx,co in combination)
        reduced=S.cancel(equation.subs(solution,simultaneous=True))
        coefficient=S.factor(S.diff(reduced,variable))
        assert S.diff(reduced,variable,2)==0
        localized_unit(coefficient,factors)
        value=S.cancel(variable-reduced/coefficient)
        assert not value.has(variable)
        steps.append({'variable':str(variable),'original_equation_linear_combination':list(map(list,combination)),
            'after_previous_eliminations':str(reduced),'unit_pivot':str(coefficient),
            'solved_value':str(value)})
        solution={x:S.cancel(v.subs(variable,value)) for x,v in solution.items()}
        solution[variable]=value
    assert set(solution)==set(expected)
    assert all(S.cancel(solution[x]-value)==0 for x,value in expected.items())
    values=[S.factor(q.subs(solution,simultaneous=True)) for q in equations]
    multipliers={idx:S.cancel(value/residual) for idx,value in enumerate(values) if value}
    assert multipliers==expected_nonzero,(tag,multipliers)
    assert any(S.cancel(value)!=0 for value in values)
    for multiplier in multipliers.values():localized_unit(multiplier,factors)
    row={idx:solution.get(x,x) for idx,x in zip(FIX.FIXED,X)}
    return row,{'localizing_polynomial':str(localizer),'unit_elimination_steps':steps,
        'full_solution':{str(x):str(v) for x,v in solution.items()},
        'exact_residual_generator':str(residual),
        'all39_residual_multipliers':{str(idx):str(v) for idx,v in multipliers.items()},
        'full_localized_ideal_equality':'successive unit-pivot elimination and all remaining equations',
        'no_extra_closed_slice_conditions_imposed':True}


def node_coordinates():
    xx,yy,hh,delta,tt=S.symbols('x y hsum delta T')
    first={i:j*(1+xx),d:(hh+delta)/2,e:(hh-delta)/2,
           o:(yy-hh*hh)/(4*j*(1+xx)**2)}
    R1=(i*i-j*j)*(4*i*i*o+j*(d+e)**2)
    assert S.cancel(R1.subs(first,simultaneous=True)-j**3*xx*(xx+2)*yy)==0
    kk=yy/j-3*xx*tt/j
    second={i:xx,k:(kk-6*m+tt)/2,n:(kk-6*m-tt)/2}
    R0=i*(j*(k+n+6*m)+3*i*(k-n))
    assert S.cancel(R0.subs(second,simultaneous=True)-xx*yy)==0
    z=S.Symbol('z')
    intersection=S.groebner([z*xx,(1-z)*yy],z,xx,yy,order='lex')
    assert [q.as_expr() for q in intersection.polys if not q.as_expr().has(z)]==[xx*yy]
    return {'S1_S2':{'coordinates':['j','u+v','u-v','x=i/j-1','y=4*i^2*o/j+(d+e)^2'],
              'inverse':{str(v):str(q) for v,q in first.items()},
              'residual_in_new_coordinates':'j^3*x*(x+2)*y',
              'x_zero_global_component':'C^{S,1}_{15}','y_zero_global_component':'C^{S,2}_{15}'},
            'old_S2':{'coordinates':['j','m','T=k-n','x=i','y=j*(k+n+6*m)+3*i*(k-n)'],
              'inverse':{str(v):str(q) for v,q in second.items()},
              'residual_in_new_coordinates':'x*y',
              'x_zero_global_component':'C^{b rho}_{15}','y_zero_global_component':'C^{S,2}_{15}'},
            'whole_fixed_completions':'C[[s1,s2,s3,x,y]]/(x*y)',
            'whole_Poisson_completions':'C[[s1,...,s14,x,y]]/(x*y)',
            'primary_decomposition_verified':'(x*y)=(x) intersect (y)',
            'full_reduced_branch_completions':'C[[15]] for each of the two different global components',
            'ordinary_scheme_intersection_completion':'C[[14]]',
            'singular_subscheme_ideal':'(x,y)',
            'normalization':'C[[s1,...,s14,x]] direct_sum C[[s1,...,s14,y]]',
            'conductor':'(x,y)',
            'dimension':15,'embedding_dimension':16,'multiplicity':2,'depth':15,
            'Hilbert_Samuel_series':'(1+t)/(1-t)^15','reduced':True,
            'Cohen_Macaulay':True,'Gorenstein':True,'embedded_associated_primes':False}


def branch_identifications(firstchart,oldchart):
    first=MOD.clean(firstchart);old=MOD.clean(oldchart)
    A.equal({idx:S.cancel(q.subs(i,j)) for idx,q in first.items()},
            MOD.NEW.family(j,S.Integer(1),d,e,o))
    zz=-j*(d+e)**2/(4*i*i)
    A.equal({idx:S.cancel(q.subs(o,zz)) for idx,q in first.items()},
            MOD.NEW.family(j,i/j,d,e,zz))
    oldbranch={idx:S.cancel(q.subs(i,0)) for idx,q in old.items()}
    A.equal(MOD.move(MOD.torus(1/j),oldbranch),MOD.OLD.family(m,k,n))
    tt=S.Symbol('T')
    sub={k:(-3*i*tt/j-6*m+tt)/2,n:(-3*i*tt/j-6*m-tt)/2}
    A.equal({idx:S.cancel(q.subs(sub,simultaneous=True)) for idx,q in old.items()},
            MOD.NEW.family(j,i/j,-m,m+i*tt/j,-tt*tt/(4*j)))
    rr,alpha=S.symbols('r alpha')
    extension=MOD.clean(MOD.s2(rr,-2*alpha))
    A.equal({idx:q.subs(rr,0) for idx,q in extension.items()},MOD.old_normal(alpha,-6*alpha))
    return {'S1_S2_x_zero_is_entire_S1_fixed_chart':True,
            'S1_S2_y_zero_is_entire_S2_fixed_chart':True,
            'old_S2_x_zero_after_chi_1_over_j_is_old_family':True,
            'old_S2_y_zero_on_i_nonzero_is_S2_and_extends_to_i_zero':True,
            'actual_S2_curve_to_old_intersection':'Q2(r,-2*alpha) at r=0 equals Q0(alpha,-6*alpha)',
            'distinct_global_branches_not_inferred_from_tangent_dimensions_alone':True}


def witness(E,lie,weights,tag,row):
    point=B.ratrow(MOD.clean(row))
    tensor,derivative,coordinates,_,normals,report=B.linear_data(point,E,lie)
    assert report['T_G_H_dimensions']==[16,13,14]
    assert report['G_Lie_kernel']==report['H_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
    assert len(normals)==2 and all(all(weights[idx]==(0,0) for idx in n) for n in normals)
    orbit=[]
    for field in lie:
        rem,col=coordinates.solve(P.sparse_column(P.lie_derivative(field,tensor)))
        assert not rem
        orbit.append(col)
    nonzero_orbit=[idx for idx,col in enumerate(orbit) if col and any(weights[v]!=(0,0) for v in col)]
    assert all(len({weights[v] for v in orbit[idx]})==1 for idx in nonzero_orbit)
    nonzero_image=[idx for idx in derivative.selected if weights[idx]!=(0,0)]
    assert [len(nonzero_orbit),len(FIX.FIXED),len(nonzero_image)]==[11,16,99]
    _,split=B.O.compact_rank([orbit[idx] for idx in nonzero_orbit]+
                        [{idx:F(1)} for idx in FIX.FIXED+nonzero_image])
    assert split['rank']==126
    columns=[P.sparse_column(P.linearized(tensor,ee)) for ee in E]
    _,fixed_rank=B.O.compact_rank([columns[idx] for idx in FIX.FIXED])
    assert fixed_rank['rank']==11
    for weight in sorted(set(weights)-{(0,0)}):
        indices=[idx for idx,w in enumerate(weights) if w==weight]
        image_rank=L.rank([columns[idx] for idx in indices])
        orbit_rank=L.rank([{idx:co for idx,co in col.items() if idx in indices} for col in orbit])
        assert len(indices)-image_rank==orbit_rank
    return {'tag':tag,'Euler':B.O.G.encode(point),'full_linear_data':report,
        'full_equivariant_splitting':{'dimensions':[11,16,99],
          'nonzero_weight_orbit_Lie_indices':nonzero_orbit,
          'nonzero_weight_image_Euler_indices':nonzero_image,'rank_certificate':split,
          'fixed_Jacobi_rank_certificate':fixed_rank,
          'all_nonzero_weight_tangents_are_actual_orbit_directions':True,
          'all_H_normal_directions_are_S_fixed':True},
        'entire_completion':'C[[s1,...,s14,x,y]]/(x*y)',
        'proof':'actual root-group action, equivariant unit elimination, exact full fixed ideal'}


def uniform_actions(oldchart):
    kk,hh,delta,tt,aa,KK=S.symbols('kappa hsum delta T alpha K')
    target=MOD.s1(S.Integer(2),S.Integer(0))
    for rr in [S.Integer(1),S.Integer(-1)]:
        row=MOD.NEW.family(kk,rr,(hh+delta)/2,(hh-delta)/2,-hh*hh/(4*kk))
        normal=MOD.move(MOD.torus(1/kk),MOD.move(MOD.shear(hh/(2*rr*kk)),row))
        if rr==-1:normal=MOD.move(MOD.weyl(),normal)
        sigma=2/(rr*delta)
        normal=MOD.move(MOD.torus(1/sigma),{idx:sigma*co for idx,co in normal.items()})
        A.equal(normal,target)
    row0={45:-aa,52:aa,75:kk,77:-3*aa+tt/2,82:aa,93:aa,95:-3*aa-tt/2,97:-tt*tt/(4*kk)}
    normal=MOD.move(MOD.torus(1/kk),MOD.move(MOD.shear(tt/(2*kk)),row0))
    A.equal(normal,MOD.old_normal(aa,-6*aa))
    normal=MOD.move(MOD.torus(aa),{idx:co/aa for idx,co in normal.items()})
    A.equal(normal,MOD.old_normal(S.Integer(1),S.Integer(-6)))
    eta=S.diag(1,S.I,S.I,1,-S.I)*MOD.weyl()
    assert eta**2==-S.eye(5) and eta.T*B.omega_matrix()*eta==B.omega_matrix()
    base=MOD.old_normal(S.Integer(1),S.Integer(-6))
    A.equal(MOD.move(eta,base),{idx:-co for idx,co in base.items()})
    kt={k:(KK-6*m+tt)/2,n:(KK-6*m-tt)/2}
    chart={idx:S.cancel(co.subs(kt,simultaneous=True)) for idx,co in MOD.clean(oldchart).items()}
    moved={idx:-co for idx,co in MOD.move(eta,chart).items()}
    expected={idx:S.cancel(co.subs({i:-i,tt:-tt},simultaneous=True)) for idx,co in chart.items()}
    A.equal(moved,expected)
    ss,uu=S.symbols('s u',nonzero=True)
    stor=S.diag(ss,1/uu,uu,1/ss,uu)
    assert eta*stor*eta.inv()==S.diag(1/ss,1/uu,uu,ss,uu)
    return {'S1_S2':{'entire_locus':'k*r*(u-v)!=0, r^2=1, F=0',
               'one_H_orbit':True,'shear':'(u+v)/(2*r*k)','first_torus_chi':'1/k',
               'apply_W_if':'r=-1','Poisson_scalar':'2/(r*(u-v))',
               'final_torus_chi':'r*(u-v)/2','full_G_stabilizer':'S','full_H_stabilizer':'S'},
            'old_S2':{'entire_fixed_locus':'j*m!=0, i=0, k+n+6*m=0 in the stated fixed chart',
               'canonical_old_locus':'Q0(alpha,-6*alpha), alpha!=0','one_H_orbit':True,
               'shear':'(k-n)/(2*j)','first_torus_chi':'1/j',
               'Poisson_scalar':'1/m','final_torus_chi':'m',
               'full_G_stabilizer':'S','full_H_stabilizer':'S semidirect mu2',
               'finite_generator_G_matrix':MOD.OLD.GEO.encode_matrix(eta),
               'finite_generator_Poisson_scalar':'-1','finite_generator_square':'-I5',
               'finite_generator_S_conjugation':'(s,u)->(1/s,u)',
               'finite_generator_full_fixed_chart_action':'(i,j,m,T,K)->(-i,j,m,-T,K)',
               'finite_generator_node_normal_action':'(x,y)->(-x,y)'},
            'all_uniform_transports_verified_on_whole_Euler_space':True,
            'full_stabilizer_exhaustion_reference':'lem:fivefold-s-moduli-transporter and full normalizer lemma'}


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    equations,weights,fixed=FIX.all_fixed_equations(E)
    firstchart,first=eliminate(equations,'S1_S2')
    oldchart,old=eliminate(equations,'old_S2')
    records=[witness(E,lie,weights,'S1_S2',MOD.s1(S.Integer(2),S.Integer(0))),
             witness(E,lie,weights,'old_S2',MOD.old_normal(S.Integer(1),S.Integer(-6)))]
    sources=[Path(__file__),Path(FIX.__file__),Path(MOD.__file__),Path(MOD.NEW.__file__),Path(B.__file__)]
    return {'date':'2026-12-10','version':'v0.57','field':'Q and Q(i)',
        'source_sha256':{str(path.relative_to(ROOT)):sha256(path.read_bytes()).hexdigest() for path in sources},
        'whole_fixed_model':fixed,'localized_full_fixed_charts':{'S1_S2':first,'old_S2':old},
        'two_full126_witnesses':records,'node_algebra':node_coordinates(),
        'full_branch_identifications':branch_identifications(firstchart,oldchart),
        'uniform_full_groups_and_transports':uniform_actions(oldchart),
        'scope':{'two_entire_nonzero_H_intersection_orbits':True,
                 'exactly_two_global_components_through_every_displayed_point':True,
                 'whole_Poisson_local_rings_not_only_fixed_rings':True,
                 'finite_jet_extrapolation_used':False,'zero_parameter_loci_classified':False,
                 'all_boundary_intersections_classified':False,'new_global_components_claimed':False}}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: full S1/S2 and old-S/S2 nodes, complete two branches, uniform nonzero strata, full G/H groups')


if __name__=='__main__':main()
