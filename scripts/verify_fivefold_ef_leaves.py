#!/usr/bin/env python3
"""Exact affine Lie--Poisson forms and leaf geometry of the two E/F planes.

The full Euler planes are imported from the component verifier.  This verifier
reconstructs the chart tensor for all parameters and checks coordinate inverses,
every bracket, maximal Pfaffians, kernel one-forms, Darboux pairs, and the F
Jordan specialization.  Completeness of rational centres and symplectic leaves
uses the elementary manuscript arguments, not numerical parameter sampling.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_rho_leaves as R
import verify_fivefold_constant_strata as C

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ef_leaves.json'


def zero(value):
    return S.cancel(S.expand(value)) == 0


def matrix_encode(matrix):
    return [[str(S.factor(value)) for value in row] for row in matrix.tolist()]


def bracket(f,g,matrix,variables):
    return S.factor((S.Matrix([S.diff(f,x) for x in variables]).T*matrix*
                     S.Matrix([S.diff(g,x) for x in variables]))[0])


def pfaffian4(matrix,indices=(0,1,2,3)):
    i,j,k,l=indices
    return S.factor(matrix[i,j]*matrix[k,l]-matrix[i,k]*matrix[j,l]
                    +matrix[i,l]*matrix[j,k])


def compute():
    E,_,_,_=C.chart_model()
    a,b,c,d,e=old=S.symbols('a b c d e')
    x1,x2,y1,y2,y3=new=S.symbols('x1 x2 y1 y2 y3')
    u,v=S.symbols('u v')
    tau=S.symbols('tau',nonzero=True)
    dilation=S.diag(tau,tau,tau,1/tau,1/tau)
    reports={}
    for name in ('E','F'):
        row=G.family(name,u,v)
        dilated=G.A.pullback(dilation,row,tau)
        G.A.equal({i:tau**2*value for i,value in dilated.items()},
                  G.family(name,u/tau**2,v))
        original=R.chart_matrix(row,E,old)
        if name=='E':
            coordinates=S.Matrix([(4*a-3*c)/8,d,(4*d-3*e)/4,
                                  a+S.sqrt(3)*b+3*c/4,a-S.sqrt(3)*b+3*c/4])
            W=S.Matrix([[0,72,72],[24,-S.sqrt(3)*(v+24),S.sqrt(3)*(v+24)]])
            constant=3*u/4
            theta=S.sqrt(3)*(v+24)/12
            relation=S.Matrix([-theta,-1,1])
            darboux=[x1/(72*y2),y2]
            expected_pfaffian=1728*y1*y2
            domain='all u,v in C'
        else:
            coordinates=S.Matrix([(a-2*c)/3,d+v*b/3,a+2*b+c,b-d+e,
                                  (v+2)*(a+c)-(2*v+3)*b])
            W=S.Matrix([[2,0,2],[-2*(v+2),1,2*v+3]])
            constant=u
            theta=4*v+7
            relation=S.Matrix([-1,-theta,1])
            darboux=[x1/(2*y1),y1]
            expected_pfaffian=-2*y1*y2
            domain='all u in C and v != -7/4; Jordan parameter treated separately'
        change=coordinates.jacobian(old)
        determinant=S.factor(change.det())
        assert determinant != 0
        inverse=dict(zip(old,change.inv()*S.Matrix(new)))
        assert all(zero(value.subs(inverse,simultaneous=True)-target)
                   for value,target in zip(coordinates,new))
        forward=dict(zip(new,coordinates))
        assert all(zero(inverse[target].subs(forward,simultaneous=True)-target) for target in old)
        transformed=(change*original*change.T).applyfunc(
            lambda value:S.factor(value.subs(inverse,simultaneous=True)))
        expected=S.zeros(5)
        expected[0,1],expected[1,0]=constant,-constant
        for i in range(2):
            for j in range(3):
                expected[i,j+2]=W[i,j]*new[j+2]
                expected[j+2,i]=-expected[i,j+2]
        assert all(zero(value) for value in transformed-expected)
        assert W*relation == S.zeros(2,1)
        kernel=S.Matrix([0,0]+[relation[j]/new[j+2] for j in range(3)])
        assert all(zero(value) for value in expected*kernel)
        assert zero(pfaffian4(expected)-expected_pfaffian)
        assert zero(bracket(*darboux,expected,new)-1)
        if name=='F':
            assert zero(determinant+(4*v+7))
        else:
            assert zero(determinant+9*S.sqrt(3)/8)
        reports[name]={
            'parameter_scope':domain,
            'H_dilation_verified':'tau^2 * diag(tau,tau,tau,tau^-1,tau^-1)^* Pi(u,v) = Pi(u/tau^2,v)',
            'Euler_family':G.encode(row),
            'coordinates':list(map(str,coordinates)),
            'coordinate_Jacobian_determinant':str(determinant),
            'inverse':{str(x):str(S.factor(inverse[x])) for x in old},
            'all_coordinate_inverses_verified':True,
            'all_ten_brackets_verified':True,
            'quotient_bracket_x1_x2':str(constant),
            'weight_matrix':matrix_encode(W),
            'arithmetic_parameter_theta':str(theta),
            'kernel_exponents':list(map(str,relation)),
            'rank_four_pfaffian_on_y1_y2_nonzero':str(expected_pfaffian),
            'rational_Darboux_pair':list(map(str,darboux)),
            'full_rational_centre_uses_manuscript_proof':{
                'theta_not_rational':'C',
                'theta=m/n_in_lowest_terms_n_positive':
                    'C(y3^n/(y1^m*y2^n))' if name=='E' else 'C(y3^n/(y1^n*y2^m))'},
            'leaf_open':'A2_(x1,x2) x Gm3_(y1,y2,y3)',
            'rational_theta_leaves_uses_proof':'each Casimir fibre is A2 x Gm2',
            'irrational_theta_leaves_uses_proof':'all leaves meeting the displayed open are Zariski dense',
        }

    # The excluded F parameter has a genuine Jordan action, not a diagonal
    # theta=0 limit.  Work on a rational chart where y1 and y2 are invertible.
    v0=-S.Rational(7,4)
    x,dd,yy,ww,zz=jnew=S.symbols('x D y w zeta')
    jcoords=S.Matrix([(a-2*c)/3,d-7*b/12,a+2*b+c,b-d+e,
                      (a-S.Rational(3,2)*b+c)/(a+2*b+c)])
    jj=jcoords.jacobian(old)
    linear_target=S.Matrix([x,dd,yy,ww,yy*zz])
    linear_coords=S.Matrix(list(jcoords[:4])+[a-S.Rational(3,2)*b+c])
    ji=dict(zip(old,linear_coords.jacobian(old).inv()*linear_target))
    assert all(zero(value.subs(ji,simultaneous=True)-target) for value,target in zip(jcoords,jnew))
    assert all(zero(ji[target].subs(dict(zip(jnew,jcoords)),simultaneous=True)-target) for target in old)
    original=R.chart_matrix(G.family('F',u,v0),E,old)
    jm=(jj*original*jj.T).applyfunc(lambda value:S.factor(value.subs(ji,simultaneous=True)))
    expected=S.zeros(5)
    for i,j,value in [(0,1,u),(0,2,2*yy),(1,2,-yy/2),(1,3,ww),(1,4,S.Rational(7,8))]:
        expected[i,j],expected[j,i]=value,-value
    assert all(zero(value) for value in jm-expected)
    kernel=S.Matrix([0,0,0,-S.Rational(7,8)/ww,1])
    assert all(zero(value) for value in expected*kernel)
    assert zero(pfaffian4(expected)+2*yy*ww)
    assert zero(bracket(x/(2*yy),yy,expected,jnew)-1)
    # The holomorphic first integral exp(8*zeta/7)/w is checked by its
    # logarithmic differential; connected fibres and density use the proof.
    analytic_log_gradient=S.Matrix([0,0,0,-1/ww,S.Rational(8,7)])
    assert all(zero(value) for value in expected*analytic_log_gradient)
    reports['F_Jordan']={
        'parameter_v':'-7/4','parameter_u':'arbitrary complex number',
        'coordinates':list(map(str,jcoords)),
        'inverse':{str(t):str(S.factor(ji[t])) for t in old},
        'all_coordinate_inverses_verified':True,'all_ten_brackets_verified':True,
        'Poisson_matrix':matrix_encode(expected),
        'rank_four_pfaffian_on_y_w_nonzero':str(-2*yy*ww),
        'kernel_one_form':'d zeta - (7/8) d w/w',
        'holomorphic_first_integral':'exp(8*zeta/7)/w',
        'full_rational_centre_uses_manuscript_proof':'C',
        'leaf_open':'A2_(x,D) x Gm2_(y,w) x A1_zeta',
        'all_open_leaves_uses_proof':'connected holomorphic fibres, analytically A3 x Gm, Zariski dense',
        'rational_Darboux_pair':[str(x/(2*yy)),str(yy)],
    }
    dependencies=[Path(__file__),Path(G.__file__),Path(R.__file__),Path(C.__file__)]
    return {
        'date':'2026-12-08','version':'v0.39',
        'field':'Q(sqrt(3))(u,v) for E, Q(u,v) for F',
        'direct_source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'families':reports,
        'whole_dense_affine_planes_not_only_samples':True,
        'all_finite_parameters_covered_with_Jordan_specialization':True,
        'full_projective_boundary_leaf_classification_not_claimed':True,
        'formal_proof_assistant_not_used':True,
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
    print('PASS: E/F full affine planes, exact normal forms, centre/leaf kernels, Darboux pairs and Jordan specialization.')
