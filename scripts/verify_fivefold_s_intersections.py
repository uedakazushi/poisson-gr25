#!/usr/bin/env python3
"""Entire126 completions at the nonzero S3/S4 and S4/S5 crossings.

2026-12-10 / v0.57. Rebuild the entire39 fixed Jacobi quadrics and certify
an enlarged exact chart on c*(c-i)*(c+i) != 0, with residual
    i*(c+2*i)*(2*c+i)*D^2.
At the two stated crossings the full126 splitting is11+16+99. Actual group
actions and equivariant elimination yield C[[14,r,z]]/(r*z^2), not only a
fixed slice or a finite jet. An exact scalar/torus identity covers every
nonzero curve parameter. The zero parameters and other strata are excluded.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import os
import shutil
import subprocess
import tempfile
import sympy as S
import verify_fivefold_s_fixed_decomposition as D
import verify_fivefold_s_torus_moduli as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s_intersections.json'
B,P,V,L,F,A=D.B,D.P,D.V,D.L,D.F,D.A
X=D.X
a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p=X


def encode(row):
    return A.encode({idx:S.sympify(co) for idx,co in row.items() if co})


def check_same_ideal(left,right,variables):
    lhs=S.groebner(left,*variables,order='grevlex',domain=S.QQ)
    rhs=S.groebner(right,*variables,order='grevlex',domain=S.QQ)
    assert all(rhs.reduce(q)[1]==0 for q in left)
    assert all(lhs.reduce(q)[1]==0 for q in right)


def intersection(left,right,variables):
    auxiliary=S.Symbol('auxiliary')
    basis=S.groebner([auxiliary*q for q in left]+[(1-auxiliary)*q for q in right],
                     auxiliary,*variables,order='lex',domain=S.QQ)
    return [q.as_expr() for q in basis.polys if not q.as_expr().has(auxiliary)]


def compare_localized_ideals(equations,J,localizer,singular):
    poly=lambda q:str(q).replace('**','^')
    source='LIB "elim.lib";\nring R=0,(a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p),dp;\n'
    source+='ideal I='+','.join(map(poly,equations))+';\n'
    source+='ideal J='+','.join(map(poly,J))+';\nideal U='+poly(localizer)+';\n'
    source+='list LI=sat(I,U);list LJ=sat(J,U);ideal GI=std(LI[1]);ideal GJ=std(LJ[1]);\n'
    source+='if(size(reduce(GI,GJ))!=0 || size(reduce(GJ,GI))!=0){print("FAIL enlarged chart");quit;}\n'
    source+='print("EXACT_ENLARGED_S_CHART_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='poisson_s_intersections_') as td:
        path=Path(td)/'chart.sing';path.write_text(source)
        result=subprocess.run([singular,'-q',str(path)],text=True,capture_output=True,timeout=60)
    output=result.stdout+'\n'+result.stderr
    assert result.returncode==0 and 'EXACT_ENLARGED_S_CHART_PASS' in output,output
    assert 'FAIL' not in output and not any(line.lstrip().startswith('?') for line in output.splitlines()),output
    return sha256(source.encode()).hexdigest()


def enlarged_chart(equations,singular):
    localizer=c*(c-i)*(c+i)
    Dpoly=c*d-c*e+2*c*m-d*i-e*i
    residual=i*(c+2*i)*(2*c+i)*Dpoly**2
    solution={a:0,b:0,g:0,h:0,o:0,j:0,
        l:m-i*(d+e)/c,k:3*(c*m-i*e)/(i-c),n:3*(c*m-i*e)/(i-c),
        p:-i*(d+m)*(c*e-c*m+d*i+e*i)/(c*(c+i)**2),
        f:(d+m)*(c*e-c*m+d*i+e*i)/(c+i)**2}
    graph={x:S.sympify(solution.get(x,x)) for x in X}
    values=[S.factor(q.subs(solution,simultaneous=True)) for q in equations]
    multipliers=[S.cancel(q/residual) for q in values]
    denominator=c*(c-i)**2*(c+i)**2
    scalars=[S.cancel(q*denominator) for q in multipliers]
    assert any(scalars) and all(q.is_Rational for q in scalars)
    for expr in solution.values():
        den=S.denom(S.cancel(expr))
        assert S.cancel(localizer**4/den).is_polynomial(*X)
    J=[S.fraction(S.cancel(x-value))[0] for x,value in solution.items()]+[residual]
    program_hash=compare_localized_ideals(equations,J,localizer,singular)
    record={'localizing_polynomial':str(localizer),'remaining_coordinates':['c','i','d','e','m'],
        'full_elimination_graph':{str(x):str(expr) for x,expr in graph.items()},
        'D':str(Dpoly),'exact_residual_generator':str(S.expand(residual)),
        'all39_residual_multipliers':list(map(str,multipliers)),
        'common_denominator':str(denominator),'rational_residual_scalars':list(map(str,scalars)),
        'all_denominators_units_on_stated_open':True,
        'full39_ideal_and_graph_plus_residual_have_equal_localized_ideals':True,
        'comparison_by_exact_saturation_both_inclusions':True,
        'singular_program_sha256':program_hash,
        'i_not_inverted':True}
    return graph,localizer,Dpoly,residual,record


def full_split(point,E,lie,weights):
    tensor,derivative,coordinates,_,normals,report=B.linear_data(point,E,lie)
    assert report['T_G_H_dimensions']==[16,13,14]
    assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
    assert len(normals)==2 and all(all(weights[idx]==(0,0) for idx in row) for row in normals)
    derivative_columns=[P.sparse_column(P.linearized(tensor,ee)) for ee in E]
    orbit=[]
    for field in lie:
        remainder,row=coordinates.solve(P.sparse_column(P.lie_derivative(field,tensor)))
        assert not remainder;orbit.append(row)
    nonzero_orbit=[idx for idx,row in enumerate(orbit) if row and any(weights[z]!=(0,0) for z in row)]
    nonzero_image=[idx for idx in derivative.selected if weights[idx]!=(0,0)]
    assert nonzero_orbit==list(range(11)) and len(nonzero_image)==99
    _,fixed_rank=B.O.compact_rank([derivative_columns[idx] for idx in D.FIXED])
    assert fixed_rank['rank']==11
    full=[orbit[idx] for idx in nonzero_orbit]+[{idx:F(1)} for idx in D.FIXED+nonzero_image]
    _,split=B.O.compact_rank(full);assert split['rank']==126
    weight_checks=[]
    for weight in sorted(set(weights)-{(0,0)}):
        indices=[idx for idx,w in enumerate(weights) if w==weight]
        rank_image=L.rank([derivative_columns[idx] for idx in indices])
        rank_orbit=L.rank([{idx:co for idx,co in row.items() if idx in indices} for row in orbit])
        assert len(indices)-rank_image==rank_orbit
        weight_checks.append({'weight':list(weight),'Euler_dimension':len(indices),
            'Jacobi_rank':rank_image,'orbit_rank':rank_orbit})
    useful={key:report[key] for key in ('T_G_H_dimensions','full126_Jacobi_rank',
        'full_G_orbit','full_H_orbit','G_Lie_kernel','H_Lie_kernel','normal_Euler_basis')}
    return {'full126_linear_data':useful,'fixed_Jacobi_rank':fixed_rank,
        'dimension_split':[11,16,99],'nonzero_weight_orbit_indices':nonzero_orbit,
        'nonzero_weight_image_Euler_indices':nonzero_image,
        'full126_direct_sum_certificate':split,'all_nonzero_weight_tangents_are_orbit_directions':True,
        'weight_by_weight_dimensions':weight_checks,'all_two_normal_directions_S_fixed':True}


def branch_gauges(graph,Dpoly,equations):
    row={idx:expr for idx,expr in zip(D.FIXED,graph.values()) if expr}
    md=(Dpoly-2*c*m) # D without its m term
    m_on_D=-md/(2*c)
    doubled={idx:S.cancel(expr.subs(m,m_on_D)) for idx,expr in row.items()}
    A.equal(doubled,D.family4(c,i,d,e))
    raw3={idx:S.cancel(expr.subs(c,-2*i)) for idx,expr in row.items()}
    A.equal(M.move(M.torus(1/i),M.move(M.shear(-m/i),raw3)),M.s3(d+2*m,e+2*m))
    raw5={idx:S.cancel(expr.subs(i,0)) for idx,expr in row.items()}
    A.equal(raw5,D.family5(c,d,e,-3*m))
    for family in (doubled,raw3,raw5):
        sub={x:family.get(idx,S.Integer(0)) for x,idx in zip(X,D.FIXED)}
        assert all(S.cancel(q.subs(sub,simultaneous=True))==0 for q in equations)
    return {'D_zero_graph_equals_whole_raw_S4_family':True,
        'c_plus_2i_zero_graph_normalizes_to_S3':{'torus_chi':'1/i','shear':'-m/i','parameters':['d+2*m','e+2*m']},
        'i_zero_graph_equals_whole_raw_S5_family':{'parameters':['c','d','e','-3*m']},
        'three_actual_branch_families_satisfy_all39_equations':True}


def local_algebra():
    r,z=S.symbols('r z');variables=(r,z)
    ideal=[r*z*z];primary=[[r],[z*z]];minimal=[[r],[z]];radical=[r*z]
    check_same_ideal(ideal,intersection(*primary,variables),variables)
    check_same_ideal(radical,intersection(*minimal,variables),variables)
    basis=S.groebner(ideal,*variables,domain=S.QQ)
    nil=r*z
    assert basis.reduce(nil)[1]!=0 and basis.reduce(nil*nil)[1]==0
    multiple=intersection(ideal,[nil],variables)
    colon=[S.cancel(q/nil) for q in multiple]
    check_same_ideal(colon,[z],variables)
    check_same_ideal(primary[0]+primary[1],[r,z*z],variables)
    check_same_ideal(minimal[0]+minimal[1],[r,z],variables)
    return {'transverse_coordinates':['r','z'],'entire_transverse_ideal':['r*z^2'],
        'primary_decomposition':[['r'],['z^2']],'minimal_primes':[['r'],['z']],
        'radical_ideal':['r*z'],'embedded_associated_primes':[],
        'nilradical_generator':'r*z','nilradical_square_zero':True,
        'nilradical_annihilator':['z'],'nilradical_free_rank1_over_reduced_S4':True,
        'reduced_union':'C[[s1,...,s14,r,z]]/(r*z)',
        'reduced_branch_intersection':'C[[s1,...,s14]]',
        'primary_component_intersection':'C[[s1,...,s14,z]]/(z^2)',
        'simple_branch_entire_reduced_completion':'C[[s1,...,s14,z]]',
        'doubled_branch_entire_reduced_completion':'C[[s1,...,s14,r]]',
        'doubled_primary_component_completion':'C[[s1,...,s14,r,z]]/(z^2)',
        'component_generic_multiplicities':[1,2],
        'full_dimension':15,'embedding_dimension':16,'Hilbert_Samuel_multiplicity':3,
        'associated_graded_Hilbert_series':'(1+t+t^2)/(1-t)^15',
        'depth':15,'Cohen_Macaulay':True,'Gorenstein':True,'hypersurface':True,
        'simple_branch_and_doubled_branch_reduced_supports_smooth':True,
        'proof':'coordinate primary ideals, exact intersections and colon; hypersurface nonzerodivisor'}


def alternate_chart_and_t1(equations,weights,E,lie,singular):
    localizer=c*(c+i)
    mm=i*e/c+(i-c)*k/(3*c)
    ll=-i*d/c+(i-c)*k/(3*c)
    ff=S.cancel((d+mm)*(c*e-c*mm+d*i+e*i)/(c+i)**2)
    solution={a:0,b:0,g:0,h:0,o:0,j:0,n:k,m:mm,l:ll,f:ff,p:-i*ff/c}
    Y=3*(d-e)-2*k
    residual=i*(c+2*i)*(2*c+i)*Y**2
    values=[S.factor(q.subs(solution,simultaneous=True)) for q in equations]
    denominator=9*c*(c+i)**2
    scalars=[S.cancel(q*denominator/residual) for q in values]
    assert any(scalars) and all(q.is_Rational for q in scalars)
    J=[S.fraction(S.cancel(x-expr))[0] for x,expr in solution.items()]+[residual]
    program_hash=compare_localized_ideals(equations,J,localizer,singular)
    u,scalar=S.symbols('u scalar',nonzero=True)
    curve=M.s4(S.Integer(1),u)
    base={idx:S.cancel(co.subs(u,1)) for idx,co in curve.items()}
    point=B.ratrow(base);sub={x:S.Rational(str(point.get(idx,0))) for x,idx in zip(X,D.FIXED)}
    assert localizer.subs(sub)==2 and Y.subs(sub)==0
    assert all(q.subs(sub)==0 for q in equations)
    linear=full_split(point,E,lie,weights)
    smooth=S.symbols('v0:4');z=S.Symbol('z');newvars=(*smooth,z)
    inverse={c:1+smooth[0],i:1+smooth[1],d:2+smooth[2],e:smooth[3]}
    inverse[k]=S.cancel((3*d-3*e-z).subs(inverse,simultaneous=True)/2)
    jac=S.Matrix([inverse[x] for x in (c,i,d,e,k)]).jacobian(newvars)
    assert jac.det()==-S.Rational(1,2)
    transformed=S.factor(residual.subs(inverse,simultaneous=True))
    unit=S.cancel(transformed/z**2);assert unit.subs(dict.fromkeys(newvars,0))==9
    graph={idx:S.sympify(solution.get(x,x)) for x,idx in zip(X,D.FIXED)}
    reduced={idx:S.cancel(expr.subs(k,3*(d-e)/2)) for idx,expr in graph.items()}
    A.equal(reduced,D.family4(c,i,d,e))
    A.equal(M.move(M.torus(1/scalar),{idx:scalar*co for idx,co in base.items()}),
            {idx:co.subs(u,scalar) for idx,co in curve.items()})
    return {'alternative_open':'c*(c+i)!=0','remaining_coordinates':['c','i','d','e','k'],
        'exact_elimination_graph':{str(x):str(expr) for x,expr in solution.items()},
        'Y':str(Y),'full_residual_generator':str(S.expand(residual)),
        'residual_common_denominator':str(denominator),'all39_rational_residual_scalars':list(map(str,scalars)),
        'exact_localized_full_ideal_both_inclusions':True,'singular_program_sha256':program_hash,
        'c_minus_i_not_inverted':True,'Y_zero_graph_equals_full_S4_family':True,
        'entire_Euler_curve':encode(curve),'parameter_open':'u!=0','representative_parameter':'1',
        'representative_Euler':encode(base),'full126_split':linear,
        'local_coordinate_Y':'3*(d-e)-2*k','four_smooth_fixed_coordinates':['c-1','i-1','d-2','e'],
        'inverse_coordinate_Jacobian':'-1/2','remaining_unit':str(unit),'remaining_unit_at_origin':'9',
        'entire_completion':'C[[s1,...,s15,z]]/(z^2)',
        'unique_global_component_through_every_stated_point':'S4',
        'all_nonzero_u_one_H_orbit':True,'scalar_and_character_from_representative':['u','1/u'],
        'whole_Euler_orbit_identity_checked':True,'full_dimension':15,'embedding_dimension':16,
        'generic_and_local_multiplicity':2,'depth':15,'Cohen_Macaulay':True,'Gorenstein':True,
        'embedded_associated_primes':[],'nilradical':'(z)','nilradical_square_zero':True,
        'nilradical_free_rank1_over_reduced_S4':True,'u_zero_or_t_minus_one_asserted':False}


def special_t_identifications():
    u=S.Symbol('u',nonzero=True)
    source_zero=M.s5(-2*u,-3*u)
    zero=M.move(M.shear(u),M.move(M.weyl(),source_zero))
    A.equal(zero,M.s4(S.Integer(0),u))
    source_half=M.s3(u,3*u)
    half=M.move(M.torus(-S.Rational(1,2)),M.move(M.shear(u/2),M.move(M.weyl(),source_half)))
    A.equal(half,M.s4(-S.Rational(1,2),u))
    return {'parameter_open':'u!=0',
        't_zero':{'source':'Q5(-2*u,-3*u)','target':'Q4(0,u)',
            'successive_pullbacks':['W','U24(u)'],'all126_Euler_identity_checked':True,
            'entire_completion':'C[[s1,...,s14,r,z]]/(r*z^2)',
            'all_passing_components':['S4','S5']},
        't_minus_one_half':{'source':'Q3(u,3*u)=Q4(-2,-u)','target':'Q4(-1/2,u)',
            'successive_pullbacks':['W','U24(u/2)','T(-1/2)'],'all126_Euler_identity_checked':True,
            'entire_completion':'C[[s1,...,s14,r,z]]/(r*z^2)',
            'all_passing_components':['S3','S4']},
        't_minus_one_separate_theorem':'thm:fivefold-s24-full-local',
        'other_t_all_point_uniformity_asserted':False}


def compute(singular):
    E,_,_,lie=B.O.G.C.C.chart_model()
    equations,weights,fixed=D.all_fixed_equations(E)
    graph,localizer,Dpoly,residual,chart=enlarged_chart(equations,singular)
    gauges=branch_gauges(graph,Dpoly,equations)
    u,scalar=S.symbols('u scalar',nonzero=True)
    cases=[]
    specifications=[('S3/S4',M.s3(u,3*u),S.Integer(1),'S3'),
                    ('S4/S5',M.s5(u,3*u/2),S.Integer(2),'S5')]
    smooth=S.symbols('s0:3');r,z=S.symbols('r z');newvars=(*smooth,r,z)
    remaining=(c,i,d,e,m)
    for tag,curve,base,simple in specifications:
        expression={idx:S.cancel(co.subs(u,base)) for idx,co in curve.items()}
        point=B.ratrow(expression)
        point_sub={x:S.Rational(str(point.get(idx,0))) for x,idx in zip(X,D.FIXED)}
        assert localizer.subs(point_sub)!=0 and Dpoly.subs(point_sub)==0
        assert all(q.subs(point_sub)==0 for q in equations)
        if tag=='S3/S4':
            A.equal(curve,M.s4(S.Integer(-2),-u))
            inverse={i:1+smooth[0],d:1+smooth[1],e:3+smooth[2]}
            inverse[c]=r-2*inverse[i]
            forward={smooth[0]:i-1,smooth[1]:d-1,smooth[2]:e-3,r:c+2*i,z:Dpoly}
            simple_factor=c+2*i
        else:
            A.equal(curve,D.family4(S.Integer(1),S.Integer(0),u/2,-u/2))
            inverse={c:1+smooth[0],d:1+smooth[1],e:-1+smooth[2],i:r}
            forward={smooth[0]:c-1,smooth[1]:d-1,smooth[2]:e+1,r:i,z:Dpoly}
            simple_factor=i
        inverse[m]=S.cancel((z-c*d+c*e+d*i+e*i).subs(inverse,simultaneous=True)/(2*inverse[c]))
        assert all(S.cancel(expr.subs(inverse,simultaneous=True)-new)==0 for new,expr in forward.items())
        inverse_jac=S.Matrix([inverse[x] for x in remaining]).jacobian(newvars)
        determinant=S.factor(inverse_jac.det())
        assert determinant.subs(dict.fromkeys(newvars,0))!=0
        transformed=S.factor(residual.subs(inverse,simultaneous=True))
        unit=S.cancel(transformed/(r*z*z))
        assert unit.is_polynomial(*newvars) and unit.subs(dict.fromkeys(newvars,0))!=0
        assert S.cancel(simple_factor.subs(inverse,simultaneous=True))==r
        assert S.cancel(Dpoly.subs(inverse,simultaneous=True))==z
        from_sample=M.move(M.torus(1/scalar),{idx:scalar*co for idx,co in expression.items()})
        A.equal(from_sample,{idx:co.subs(u,scalar*base) for idx,co in curve.items()})
        normalized=M.move(M.torus(u/base),{idx:(base/u)*co for idx,co in curve.items()})
        A.equal(normalized,expression)
        linear=full_split(point,E,lie,weights)
        if tag=='S3/S4':assert linear['full126_direct_sum_certificate']['nonzero_minor']=='-8640'
        cases.append({'name':tag,'parameter':'u','parameter_open':'u!=0',
            'representative_parameter':str(base),'entire_Euler_curve':encode(curve),
            'representative_Euler':encode(expression),
            'sample_localizer_value':str(localizer.subs(point_sub)),
            'full_linear_and_equivariant_split':linear,
            'forward_fixed_local_coordinates':{str(x):str(expr) for x,expr in forward.items()},
            'inverse_fixed_local_coordinates':{str(x):str(expr) for x,expr in inverse.items()},
            'inverse_coordinate_Jacobian':str(determinant),
            'transformed_full_residual':str(transformed),'unit_after_dividing_r_z_squared':str(unit),
            'unit_value_at_origin':str(unit.subs(dict.fromkeys(newvars,0))),
            'simple_component':simple,'simple_component_equation':'r=0',
            'doubled_component':'S4','doubled_primary_equation':'z^2=0','doubled_reduced_equation':'z=0',
            'all_global_components_through_every_stated_point':sorted([simple,'S4']),
            'full_completion':'C[[s1,...,s14,r,z]]/(r*z^2)',
            'all_nonzero_curve_parameters_one_H_orbit':True,
            'normalizing_H_scalar':str(base/u),'normalizing_T_character':str(u/base),
            'all_parameter_normalization_identity_checked_in_all126_Euler_coefficients':True,
            'common_reduced_intersection_is_the_formal14_dimensional_H_orbit':True,
            'other_parameter_strata_or_zero_parameter_asserted':False})
    sources=[Path(__file__),Path(D.__file__),Path(M.__file__),Path(B.__file__),Path(D.T.__file__)]
    return {'date':'2026-12-10','version':'v0.57','field':'Q',
        'full_fixed_model_recomputed_from_canonical_Euler':fixed,
        'enlarged_full_fixed_chart':chart,'actual_branch_identifications':gauges,
        'crossing_cases':cases,'common_local_algebra':local_algebra(),
        'S4_t_equals_one_entire_nonzero_locus':alternate_chart_and_t1(equations,weights,E,lie,singular),
        'S4_special_t_zero_and_minus_one_half':special_t_identifications(),
        'full126_completion_uses_actual_group_action_and_equivariant_implicit_function_theorem':True,
        'finite_jet_extrapolation_used':False,'global_component_count_increase':0,
        'all_special_S_strata_exhausted':False,
        'source_sha256':{str(q.relative_to(ROOT)):sha256(q.read_bytes()).hexdigest() for q in sources}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=os.environ.get('SINGULAR') or shutil.which('Singular'))
    args=parser.parse_args();assert args.singular,'Provide Singular via PATH, SINGULAR, or --singular.'
    result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: entire126 S3/S4 and S4/S5 crossings r*z^2; S4 at t=1 remains double15 on every nonzero parameter.')
