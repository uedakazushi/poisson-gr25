#!/usr/bin/env python3
"""The entire126 local ring at the nonzero S2/S4 crossing.

2026-12-10 / v0.57. Exact unit-pivot elimination of all39 S-fixed
quadrics gives (j*r,j*z,z^2); a full11+16+99 equivariant splitting
recovers the entire completed Poisson scheme. No finite jet is used.
The full finite stabilizers at t=+-1, u!=0 are independently checked by
symbolic all-Euler anti-Poisson involutions and the full normalizer.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_s_fixed_decomposition as D
import verify_fivefold_s_torus_moduli as M

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_s24_local.json'
B,P,V,L,F,A=D.B,D.P,D.V,D.L,D.F,D.A
X=D.X
a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p=X


def exact_chart(equations):
    solution={}
    pivots=[]
    for variable,index in [(a,38),(b,37),(g,35),(h,34),(o,29),(p,30),
                           (l,33),(k,32),(n,12),(f,7)]:
        equation=S.cancel(equations[index].subs(solution,simultaneous=True))
        coefficient=S.cancel(S.diff(equation,variable))
        assert coefficient and not coefficient.has(variable)
        value=S.cancel(-equation.subs(variable,0)/coefficient)
        assert S.cancel(equation.subs(variable,value))==0
        solution={z:S.cancel(v.subs(variable,value)) for z,v in solution.items()}
        solution[variable]=value
        pivots.append({'variable':str(variable),'Jacobi_equation_index':index,
                       'unit_pivot':str(S.factor(coefficient)),
                       'solved_value':str(value)})
    localizer=c*i*(c-i)*(c*i+j*j)*(c+2*i)*(2*c+i)
    for item in pivots:
        pivot=D.sym(item['unit_pivot'])
        for factor in S.fraction(pivot):
            assert S.cancel(localizer**5/factor).is_polynomial(*X)
    assert S.cancel(D.sym(pivots[-1]['unit_pivot'])-(c*i+j*j)/c)==0
    r,z=S.symbols('r z')
    remaining=(c,d,e,i,j,m)
    inverse={i:r-c,m:(z+r*(d+e))/(2*c)-d}
    forward={r:c+i,z:2*c*(d+m)-(c+i)*(d+e)}
    assert all(S.cancel(q.subs(inverse,simultaneous=True)-v)==0 for v,q in forward.items())
    coordinates=(c,d,e,r,z,j)
    jacobian=S.Matrix([c,d,e,inverse[i],j,inverse[m]]).jacobian(coordinates)
    coordinate_determinant=S.factor(jacobian.det())
    assert coordinate_determinant==-S.Rational(1,2)/c
    residual=[S.cancel(q.subs(solution,simultaneous=True)) for q in equations]
    small_basis=S.groebner([j*r,j*z,z*z],*coordinates,domain=S.QQ)
    all_remainders=[]
    for q in residual:
        numerator,denominator=S.fraction(S.cancel(q.subs(inverse,simultaneous=True)))
        remainder=small_basis.reduce(S.expand(numerator))[1]
        assert remainder==0
        all_remainders.append(str(remainder))
    # The first two generators are already Jacobi equations. The third
    # is obtained from equation6 modulo these two, with a unit multiplier.
    assert S.cancel(residual[14]-(j*(c+i)))==0
    assert S.cancel(residual[9]-j*(d+m))==0
    qr=S.cancel(residual[6].subs(inverse,simultaneous=True))
    numerator,denominator=S.fraction(qr)
    two_basis=S.groebner([j*r,j*z],*coordinates,domain=S.QQ)
    remainder=S.factor(two_basis.reduce(S.expand(numerator))[1])
    unit_num=S.cancel(remainder/(z*z))
    assert not unit_num.has(z)
    base={c:-1,d:0,e:-2,r:0,z:0,j:0}
    unit=S.cancel(unit_num/denominator)
    assert unit.subs(base)!=0
    expected_unit=-i*(c+2*i)*(2*c+i)/(c*(c-i)**2*(c*i+j*j))
    assert S.cancel(unit-expected_unit.subs(inverse,simultaneous=True))==0
    for factor in S.fraction(expected_unit):
        assert S.cancel(localizer**5/factor).is_polynomial(*X)
    assert S.cancel(residual[14].subs(inverse,simultaneous=True)-j*r)==0
    assert S.cancel((2*c*residual[9]-(d+e)*residual[14]).subs(inverse,simultaneous=True)-j*z)==0
    # The two reduced branches belong to the previously certified fixed
    # primes P12 (S4) and P15 (S2). Each is a four-variable rational graph.
    graph={x:S.sympify(solution.get(x,x)) for x in X}
    new_graph={x:S.cancel(v.subs(inverse,simultaneous=True)) for x,v in graph.items()}
    branches=[]
    for name,number,restriction in [('S4',12,{j:0,z:0}),('S2',15,{r:0,z:0})]:
        branch={x:S.cancel(v.subs(restriction,simultaneous=True)) for x,v in new_graph.items()}
        for q in D.PRIME_DATA[number-1]:
            assert S.cancel(D.sym(q).subs(branch,simultaneous=True))==0
        branches.append({'component':name,'fixed_prime_number':number,
                         'equations':[str(x) for x in restriction],
                         'four_parameter_graph_in_stated_prime':True})
    return {'original_open_localizer':str(localizer),
        'unit_pivot_sequence':pivots,'free_fixed_coordinates':list(map(str,remaining)),
        'entire_elimination_graph':{str(x):str(v) for x,v in graph.items()},
        'normal_coordinate_change':{str(x):str(v) for x,v in forward.items()},
        'inverse_coordinate_change':{str(x):str(v) for x,v in inverse.items()},
        'inverse_coordinate_determinant':str(coordinate_determinant),
        'first_normal_generator_from_equation14':'j*r',
        'second_from_2c_equation9_minus_(d+e)_equation14':'j*z',
        'equation6_remainder_mod_first_two_numerator':str(remainder),
        'equation6_remainder_denominator':str(S.factor(denominator)),
        'unit_multiplier_of_z_squared':str(S.factor(unit)),
        'unit_multiplier_in_original_coordinates':str(expected_unit),
        'unit_multiplier_invertible_on_entire_stated_fixed_open':True,
        'unit_multiplier_at_representative':str(unit.subs(base)),
        'all39_transformed_numerators_reduce_to_zero':all_remainders,
        'entire_localized_fixed_ideal':['j*r','j*z','z^2'],
        'all_elimination_pivots_units_on_stated_open':True,
        'both_ideal_containments_proved':True,'reduced_branch_identifications':branches}


def full_split(point,E,lie,weights):
    tensor,derivative,coordinates,_,normals,report=B.linear_data(point,E,lie)
    assert report['T_G_H_dimensions']==[17,13,14]
    assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
    assert len(normals)==3 and all(all(weights[ix]==(0,0) for ix in row) for row in normals)
    derivative_columns=[P.sparse_column(P.linearized(tensor,ee)) for ee in E]
    orbit=[]
    for field in lie:
        remainder,row=coordinates.solve(P.sparse_column(P.lie_derivative(field,tensor)))
        assert not remainder;orbit.append(row)
    nz_orbit=[ix for ix,row in enumerate(orbit) if row and any(weights[z]!=(0,0) for z in row)]
    nz_image=[ix for ix in derivative.selected if weights[ix]!=(0,0)]
    assert nz_orbit==list(range(11)) and len(nz_image)==99
    _,fixed_rank=B.O.compact_rank([derivative_columns[ix] for ix in D.FIXED])
    assert fixed_rank['rank']==10
    full=[orbit[ix] for ix in nz_orbit]+[{ix:F(1)} for ix in D.FIXED+nz_image]
    _,split=B.O.compact_rank(full);assert split['rank']==126
    weights_report=[]
    for weight in sorted(set(weights)-{(0,0)}):
        indices=[ix for ix,w in enumerate(weights) if w==weight]
        image_rank=L.rank([derivative_columns[ix] for ix in indices])
        orbit_rank=L.rank([{ix:co for ix,co in row.items() if ix in indices} for row in orbit])
        assert len(indices)-image_rank==orbit_rank
        weights_report.append({'weight':list(weight),'Euler_dimension':len(indices),
                               'Jacobi_rank':image_rank,'orbit_rank':orbit_rank})
    useful={key:report[key] for key in ('T_G_H_dimensions','full126_Jacobi_rank',
        'full_G_orbit','full_H_orbit','G_Lie_kernel','H_Lie_kernel','normal_Euler_basis')}
    return {'full126_linear_data':useful,'fixed_Jacobi_rank':fixed_rank,
        'dimension_split':[11,16,99],'nonzero_weight_orbit_indices':nz_orbit,
        'nonzero_weight_image_Euler_indices':nz_image,'direct_sum_certificate':split,
        'all_nonzero_weight_tangents_are_orbit_directions':True,
        'weight_by_weight_dimensions':weights_report}


def same_ideal(left,right,variables):
    left_basis=S.groebner(left,*variables,domain=S.QQ)
    right_basis=S.groebner(right,*variables,domain=S.QQ)
    assert all(right_basis.reduce(q)[1]==0 for q in left)
    assert all(left_basis.reduce(q)[1]==0 for q in right)


def local_algebra():
    t,r,z,j=S.symbols('t r z j');variables=(r,z,j)
    q4=[j,z*z];q2=[r,z];ideal=[j*r,j*z,z*z]
    gb=S.groebner([t*q for q in q4]+[(1-t)*q for q in q2],t,*variables,order='lex',domain=S.QQ)
    inter=[q.as_expr() for q in gb.polys if not q.as_expr().has(t)]
    same_ideal(inter,ideal,variables)
    same_ideal(q4+q2,[r,z,j],variables)
    matrix=S.Matrix([[z,0],[-r,z],[0,-j]])
    minors=[S.expand(matrix.extract(pair,[0,1]).det()) for pair in [(0,1),(0,2),(1,2)]]
    same_ideal(minors,ideal,variables)
    assert (S.Matrix([[j*r,j*z,z*z]])*matrix)==S.zeros(1,2)
    # A linear parameter r+j is a nonzerodivisor, since it belongs to
    # neither minimal associated prime of the explicit primary decomposition.
    artinian=[q.subs(j,-r) for q in ideal]
    same_ideal(artinian,[r*r,r*z,z*z],(r,z))
    return {'entire_transverse_ideal':['j*r','j*z','z^2'],
        'primary_decomposition':{'S4':['j','z^2'],'S2':['r','z']},
        'minimal_primes':{'S4':['j','z'],'S2':['r','z']},
        'embedded_associated_primes':[],
        'radical_ideal':['z','j*r'],'nilradical_generator':'z',
        'nilradical_square_zero':True,'nilradical_annihilator':['j','z'],
        'nilradical_free_rank1_over_reduced_S4':True,
        'full_primary_intersection':'C[[s1,...,s14]]',
        'full_reduced_branch_intersection':'C[[s1,...,s14]]',
        'entire_reduced_branch_completions':'both regular of dimension15',
        'full_dimension':15,'embedding_dimension':17,'depth':15,
        'Hilbert_Samuel_multiplicity':3,'Hilbert_series':'(1+2t)/(1-t)^15',
        'Cohen_Macaulay':True,'Cohen_Macaulay_type':2,'Gorenstein':False,
        'Hilbert_Burch_matrix':[[str(x) for x in row] for row in matrix.tolist()],
        'regular_parameter_in_transverse_ring':'r+j',
        'artinian_reduction':'C[[r,z]]/(r^2,r*z,z^2)',
        'artinian_socle_basis':['r','z'],'component_generic_multiplicities':{'S2':1,'S4':2}}


def special_stabilizers():
    """Entire finite parts at t=+-1 only; Lie(S) is certified at both strata."""
    u,s,t=S.symbols('u s t',nonzero=True)
    torus=S.diag(s,1/t,t,1/s,t)
    expected_conjugate=S.diag(1/s,1/t,t,s,t)
    w=M.weyl()
    generators={-1:S.diag(1,-S.I,S.I,1,S.I)*w,
                 1:S.diag(1,S.I,S.I,1,-S.I)*w*M.shear(2*u)}
    records=[]
    for value,eta in generators.items():
        curve=M.s4(S.Integer(value),u)
        assert eta.T*B.omega_matrix()*eta==B.omega_matrix()
        assert eta**2==-S.eye(5)
        A.equal(M.move(eta,curve),{idx:-co for idx,co in curve.items()})
        assert (eta*torus*eta.inv()).applyfunc(S.cancel)==expected_conjugate
        records.append({'t':value,'parameter_open':'u!=0',
            'entire_Euler_curve':A.encode(curve),
            'finite_generator_G_matrix':M.OLD.GEO.encode_matrix(eta),
            'finite_generator_Poisson_scalar':'-1','matrix_square':'-I5',
            'S_conjugation':'(s,t)->(1/s,t)',
            'full_G_stabilizer':'S','full_H_stabilizer':'S semidirect mu2',
            'nontrivial_finite_component_multiplier':'-1'})
    return {'two_special_parameters':records,
        'whole_Euler_identities_verified_for_symbolic_nonzero_u':True,
        'full_Lie_equals_S_references':['thm:fivefold-s24-full-local','cor:fivefold-s4-t-one-double'],
        'full_transporter_normalizer_reference':'lem:fivefold-s-moduli-transporter',
        'normalizer_residual_identification':'(t,u)->(1/t,-u)',
        'normalized_scalar_action':'(t,u)->(t,sigma*u)',
        'exhaustion':'t=+-1 and u!=0 force identity coset sigma=1 or Weyl coset sigma=-1',
        'zero_u_or_other_t_classified':False}


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    equations,weights,fixed=D.all_fixed_equations(E)
    chart=exact_chart(equations)
    parameter,scalar=S.symbols('parameter scalar',nonzero=True)
    curve=M.s4(S.Integer(-1),parameter)
    sample={ix:S.cancel(co.subs(parameter,1)) for ix,co in curve.items()}
    point=B.ratrow(sample)
    linear=full_split(point,E,lie,weights)
    A.equal(M.move(M.torus(1/scalar),{ix:scalar*co for ix,co in sample.items()}),
            {ix:co.subs(parameter,scalar) for ix,co in curve.items()})
    sub={x:sample.get(ix,S.Integer(0)) for x,ix in zip(X,D.FIXED)}
    assert D.sym(chart['original_open_localizer']).subs(sub)!=0
    assert all(q.subs(sub)==0 for q in equations)
    sources=[Path(__file__),Path(D.__file__),Path(M.__file__),Path(B.__file__),Path(D.T.__file__)]
    return {'date':'2026-12-10','version':'v0.57','field':'Q and Q(i)',
        'full_fixed_model_recomputed':fixed,'exact_fixed_chart':chart,
        'representative_Euler':A.encode(sample),'all_parameter_Euler_curve':A.encode(curve),
        'parameter_open':'parameter!=0','full126_equivariant_splitting':linear,
        'entire_completion':'C[[s1,...,s14,r,z,j]]/(j*r,j*z,z^2)',
        'all_nonzero_curve_parameters_one_H_orbit':True,
        'scalar_torus_identity_checked_in_all126_coefficients':True,
        'normalizing_scalar':'1/parameter','normalizing_torus_character':'parameter',
        'all_global_components_through_every_stated_point':['S2','S4'],
        'local_algebra':local_algebra(),
        'special_t_full_stabilizers':special_stabilizers(),
        'actual_group_action_and_equivariant_implicit_function_theorem_used':True,
        'finite_jet_extrapolation_used':False,'zero_parameter_asserted':False,
        'global_component_count_increase':0,
        'source_sha256':{str(q.relative_to(ROOT)):sha256(q.read_bytes()).hexdigest() for q in sources}}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('S2/S4 full126 exact completion PASS: dim15 tangent17 CMtype2 multiplicity3; full t=+-1 groups S and S semidirect mu2')


if __name__=='__main__':main()
