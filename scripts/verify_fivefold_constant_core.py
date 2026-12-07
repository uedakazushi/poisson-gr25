#!/usr/bin/env python3
"""The nineteen known rank-four components share the constant point Q000.

All listed representatives are reconstructed in the intrinsic 126-dimensional
Euler space.  Exact 10 by 10 minors certify dominance of evaluation constants
plus the seven linear isotropy directions; the two old torus components also
use one tangent direction in their actual Cartan families.  The L/V constant
curves are checked by explicit permitted linear changes of chart coordinates.
Dominance implies closure containment by the constant-contraction argument in
the manuscript, not by a numerical tangent-space heuristic.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
from flint import fmpq
import verify_fivefold_constant_strata as C
import verify_fivefold_rho_leaves as R
import verify_fivefold_rho_stabilizers as A

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_constant_core.json'
POINT=[1,2,3,4,5]
LINEAR_LIE_INDICES=[0,4,8,9,12,13,14]


def read(name):
    return json.loads((ROOT/'certificates'/f'{name}.json').read_text())


def decode(row,values=None):
    return {int(i):S.sympify(v).subs(values or {}) for i,v in row}


def encode(row):
    return [[int(i),str(S.factor(v))] for i,v in sorted(row.items()) if v]


def matrix_encode(matrix):
    return [[str(S.factor(v)) for v in line] for line in matrix.tolist()]


def zero(value):
    return S.cancel(S.expand(value))==0


def standard_constant(alpha,beta,gamma):
    M=S.zeros(5)
    for i,j,v in [(0,2,1),(0,3,alpha),(1,3,1),(1,4,1),
                  (2,4,beta),(3,4,gamma)]:
        M[i,j],M[j,i]=v,-v
    return M


def linear_chart_GL2(p):
    a,b,c,d=list(p)
    M=S.zeros(5)
    M[:3,:3]=S.Matrix([[a*a,2*a*b,b*b],
                      [a*c,a*d+b*c,b*d],[c*c,2*c*d,d*d]])
    M[3:5,3:5]=p
    return M


def mixed_shear(matrix):
    # For a horizontal e_a wedge e_c coefficient equal to 1.
    s,t=matrix[0,4],matrix[2,3]
    M=S.eye(5)
    M[3,0]=M[4,1]=t
    M[3,1]=M[4,2]=-s
    out=(M*matrix*M.T).applyfunc(S.factor)
    assert out[0,4]==out[2,3]==0
    return M,out


def samples():
    result=[]
    def add(name,row,source,label,extra=None):
        result.append(dict(component=name,row=row,source=source,
                           membership_label=label,extra=extra or []))
    j=read('fivefold_affine_nonintegrable')
    add('C17_Ga',decode(j['sample_Euler_coordinates']),
        'fivefold_affine_nonintegrable:sample_Euler_coordinates','thm:fivefold-seventh-component')
    j=read('fivefold_one_positive')
    q=next(q for q in j['samples'] if q['name']=='minus')
    add('C16_1M',decode(q['Euler_coordinates']),
        'fivefold_one_positive:samples.minus','thm:fivefold-one-three-new-components')
    add('C15_rho',R.T.family(S.Integer(2)),
        'verify_fivefold_cubic_thickness.family(2)','thm:fivefold-cubic-thickness')
    j=read('fivefold_rho_stabilizers')
    for key,name,label in [
        ('p3','C15_rho2','cor:fivefold-ten-components'),
        ('p4','C15_rho1','cor:fivefold-ten-components'),
        ('p_minus','C15_rho_minus','prop:fivefold-rho-negative-component'),
        ('p0','C15_rho0','thm:fivefold-negative-point')]:
        add(name,decode(j['representatives'][key]['representative']),
            'fivefold_rho_stabilizers:representatives.'+key,label)
    for data in read('fivefold_torus_geometry')['families']:
        add(data['component'],decode(data['Euler_coordinates'],{'t':3}),
            'fivefold_torus_geometry:axis='+str(data['axis'])+',t=3',
            'thm:fivefold-rho-zero-torus-global')
    for data in read('fivefold_sp_geometry')['families']:
        if data['curve']==0:continue # Curves 0 and 1 give the same component.
        add(data['component'],decode(data['Euler_coordinates'],{'s':2}),
            'fivefold_sp_geometry:curve='+str(data['curve'])+',s=2',
            'thm:fivefold-zero-two-global')
    for data in read('fivefold_kernel_boundary')['samples']:
        name={'plane':'C17_K','X_axis':'C16_K','Z_axis':'C16_K28'}[data['name']]
        add(name,decode(data['Euler_coordinates']),
            'fivefold_kernel_boundary:samples.'+data['name'],
            'thm:fivefold-kernel-boundary-completion;cor:fivefold-six-components')
    j=read('intrinsic_fivefold');indices=j['T_fixed_Euler_indices']
    cartan=[{indices[i]:S.Rational(v) for i,v in row}
            for row in j['Cartan_basis_in_T_fixed_coordinates']]
    for sample in j['two_distinct_16_dimensional_component_samples']:
        row={}
        for coefficient,basis in zip(sample['Cartan_coefficients'],cartan):
            for i,v in basis.items():row[i]=row.get(i,0)+coefficient*v
        for i,v in zip(j['T_fixed_complement_Euler_indices'],
                       j['T_fixed_reduced_rays'][sample['ray']]):
            row[i]=row.get(i,0)+v
        add('Z'+str(sample['ray'])+'_16',row,
            'intrinsic_fivefold:ray='+str(sample['ray'])+',Cartan=(1,2,-1)',
            'thm:fivefold-three-components',cartan)
    assert len(result)==len({q['component'] for q in result})==17
    return result


def compute():
    E,weights,Q,lie=C.chart_model()
    a,b,c,d,e=variables=S.symbols('a b c d e')
    origin={v:0 for v in variables};point=dict(zip(variables,POINT))
    poly=lambda p:sum((S.Rational(str(v))*S.prod(x**n for x,n in zip(variables,m[:5]))
                       for m,v in p.items()),S.Integer(0))
    linear=[]
    for index in LINEAR_LIE_INDICES:
        field=S.Matrix([poly(p) for p in lie[index][:5]])
        derivative=field.jacobian(variables)
        assert all(not v.free_symbols for v in derivative)
        assert field.subs(origin)==S.zeros(5,1)
        linear.append(derivative)
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    upper=lambda M:S.Matrix([M[i,j] for i,j in pairs])
    records=[];matrices={}
    for data in samples():
        row={i:fmpq(str(v)) for i,v in data['row'].items() if v}
        matrix=R.chart_matrix(row,E,variables)
        matrices[data['component']]=matrix
        value=matrix.subs(point)
        orbit=S.Matrix.hstack(*[upper(L*value+value*L.T) for L in linear])
        evaluation=upper(matrix).jacobian(variables).subs(point)
        total=orbit.row_join(evaluation)
        extra=[]
        for row in data['extra']:
            bv=C.V.combine({i:fmpq(str(v)) for i,v in row.items()},E)
            extra.append(S.Matrix([poly(C.P.entry(bv,i,j)).subs(point) for i,j in pairs]))
        if extra: total=total.row_join(S.Matrix.hstack(*extra))
        pivots=total.rref()[1]
        assert len(pivots)==10
        determinant=S.factor(total[:,list(pivots)].det())
        assert determinant!=0 and not determinant.free_symbols
        records.append({
            'component':data['component'],'source':data['source'],
            'membership_label':data['membership_label'],
            'Euler_coordinates':encode(data['row']),
            'complete_intrinsic_Jacobi_checked':True,
            'chart_point':POINT,'constant_Poisson_rank':value.rank(),
            'linear_isotropy_rank':orbit.rank(),
            'evaluation_plus_linear_rank':orbit.row_join(evaluation).rank(),
            'actual_Cartan_family_directions':list(map(encode,data['extra'])),
            'full_dominance_matrix_shape':list(total.shape),
            'nonzero_minor_columns_zero_based':list(pivots),
            'nonzero_minor_determinant':str(determinant),
            'A10_containment_uses_dominance_and_contraction':True,
            'one_fixed_H_orbit_closure_suffices':not bool(extra),
        })

    # A surjective explicit normalization of evaluations of pi(2,4,4,4,1).
    alpha,beta,gamma,tau=S.symbols('alpha beta gamma tau')
    sample_matrix=matrices['C17_Ga']
    chosen={a:-alpha/2,b:0,c:beta/4,d:0,
            e:(gamma-1+2*alpha+beta/2)/4}
    value=sample_matrix.subs(chosen,simultaneous=True)
    shear,normalized=mixed_shear(value)
    assert all(zero(v) for v in normalized-standard_constant(alpha,beta,gamma))
    explicit={'source':'pi(2,4,4,4,1)',
              'evaluation_point':[str(chosen[x]) for x in variables],
              'linear_mixed_shear':matrix_encode(shear),
              'normalized_value':'Q_(alpha,beta,gamma)',
              'whole_three_parameter_identity_checked':True}

    # Two constant curves from the dense L/V orbits.
    stable=read('fivefold_one_stabilizers')
    curves=[]
    for name,p,chosen,torus,wanted,scale in [
        ('flat',S.Matrix([[2,-1],[-1,1]]),
         {a:1,b:1,c:1,d:tau,e:0},
         S.diag(S.Rational(1,2),1,2,1/tau,2/tau),
         9-16*S.sqrt(2)/tau**2,1/S.sqrt(2)),
        ('veronese',S.Matrix([[S.Rational(1,2),S.Rational(1,2)],
                              [S.Rational(1,2),-S.Rational(1,2)]]),
         {a:1,b:0,c:1,d:1,e:tau},
         S.diag(1,1,1,-8/tau,-8/tau),16-448/tau**2,S.Integer(1))]:
        data=stable['representatives'][name]
        original=decode(data['source_Euler_coordinates'])
        row=decode(data['canonical_Euler_coordinates'])
        basis_change=S.Matrix([[S.sympify(v) for v in line]
                               for line in data['symplectic_change_of_basis']])
        A.equal(A.pullback(basis_change,original,S.Integer(1)),row)
        matrix=scale*R.chart_matrix(row,E,variables)
        transformation=linear_chart_GL2(p)
        value=matrix.subs(chosen,simultaneous=True)
        moved=(transformation*value*transformation.T).applyfunc(S.factor)
        horizontal=moved[0,2]
        assert horizontal!=0 and moved[0,1]==moved[1,2]==0
        shear,moved=mixed_shear(moved/horizontal)
        normalized=(torus*moved*torus.T).applyfunc(S.factor)
        assert all(zero(v) for v in normalized-standard_constant(0,0,wanted))
        assert S.diff(wanted,tau)!=0
        root_square=16*S.sqrt(2)/9 if name=='flat' else S.Integer(28)
        assert zero(wanted.subs(tau**2,root_square))
        curves.append({
            'component':'C15_1L' if name=='flat' else 'C15_1V',
            'source_certificate':'fivefold_one_stabilizers:representatives.'+name,
            'all_126_Euler_conjugation_rechecked':True,
            'scalar_normalization':str(scale),
            'evaluation_point':[str(chosen[x]) for x in variables],
            'GL2_matrix':matrix_encode(p),
            'induced_linear_chart_matrix':matrix_encode(transformation),
            'horizontal_coefficient_before_scalar_normalization':str(horizontal),
            'mixed_shear':matrix_encode(shear),
            'final_torus_chart_matrix':matrix_encode(torus),
            'normalized_constant':'Q_(0,0,'+str(wanted)+')',
            'nonconstant_gamma_map':True,
            'explicit_Q000_parameter_square':str(root_square),
            'whole_Q00gamma_line_in_H_orbit_closure_uses_closedness':True,
        })
    q0=standard_constant(0,0,0)
    assert q0.rank()==4
    return {
        'date':'2026-12-08','version':'0.33','field':'Q; L curve additionally Q(sqrt(2))',
        'intrinsic_Euler_dimension':len(E),
        'constant_coordinate_order':[list(p) for p in pairs],
        'linear_isotropy_Lie_indices':LINEAR_LIE_INDICES,
        'linear_isotropy_chart_matrices':list(map(matrix_encode,linear)),
        'dominance_witnesses':records,
        'number_of_distinct_known_components_containing_all_A10':len(records),
        'explicit_affine_component_evaluation':explicit,
        'remaining_two_constant_curves':curves,
        'number_of_distinct_known_rank_four_components_through_Q000':len(records)+len(curves),
        'Q000_rank':q0.rank(),
        'Gaussian_C21_excluded_by_rank_at_most_two':True,
        'common_G_saturation_of_A10_dimension':13,
        'common_G_saturation_of_Q00gamma_dimension':11,
        'full_local_dimension_at_Q000_lower_bound':17,
        'full_local_dimension_upper_bound':24,
        'full_local_dimension_upper_bound_reference':'thm:fivefold-full-compatibility-bound',
        'all_zero_base_parameters_remain_H_moduli':True,
        'different_Q_alpha_beta_gamma_orbits_cannot_degenerate_to_Q000_uses_equal_orbit_dimensions':True,
        'unknown_components_are_not_asserted_to_pass_Q000':True,
        'L_V_containment_of_all_A10_not_determined':True,
        'formal_proof_assistant_not_used':True,
    }


def main():
    parser=ArgumentParser();parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: 17 full constant-space containments; all 19 known rank-four components through Q000')


if __name__=='__main__':main()
