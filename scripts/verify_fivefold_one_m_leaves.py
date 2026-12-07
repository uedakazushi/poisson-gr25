#!/usr/bin/env python3
"""Full rational centre and rational leaf charts of the M normal family.

Reconstruct N(s,k)=Q_M(0,s,0,k) from the complete k=1 positive-fibre
model, not from a truncated Jacobi system.  Verify the intrinsic Jacobi
identity, all five Pfaffians, a rational first integral, both rational
coordinate inverses, and the relative symplectic Pfaffian over Q(s,k).
No division by either parameter occurs, so the manuscript proves the
centre and the displayed leaf list for every complex (s,k), including s=0.
The normal form covers the semisimple open of M; its complementary
nilpotent locus is not exhausted by setting s=0 in this normal form.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_one_positive as B
import verify_fivefold_rho_leaves as L

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_one_m_leaves.json'


def normal_row(s,k):
    half=S.Rational(1,2)
    return {10:8*s*s,13:-8*s*s,15:8*s*s,19:-3*s,23:8*s*s,
            26:k,41:-8*s*s,45:3*s,52:-2*s,55:-half,62:-s,
            77:-2*s,86:half,88:-half,93:s,99:-half,103:8,119:half}


def pfaffians(matrix):
    result=[]
    for omitted in range(5):
        i,j,k,l=[v for v in range(5) if v!=omitted]
        result.append(S.factor((-1)**omitted*(matrix[i,j]*matrix[k,l]
                      -matrix[i,k]*matrix[j,l]+matrix[i,l]*matrix[j,k])))
    return S.Matrix(result)


def compute():
    source,model=B.B.compute(return_model=True)
    assert source==json.loads((ROOT/'certificates/fivefold_one_branches.json').read_text())
    s,k=S.symbols('s k')
    a,b,c,d,e=variables=S.symbols('a b c d e')
    values=[0,0,0,0,0,0,3*s,s,0,0,0,0,k]
    reconstructed=B.evaluate_model(model,values)
    row=normal_row(s,k)
    assert all(S.expand(reconstructed.get(i,0)-row.get(i,0))==0 for i in range(126))
    matrix=L.chart_matrix(row,model['E'],variables)
    r=16*s*s
    Delta=a*c-b*b
    T=a*e*e-2*b*d*e+c*d*d
    u=a*e-b*d
    Q=1+r*Delta
    F=1+8*s*b-r*Delta
    h=(T+16*Delta+(k+8*r)*Delta**2)/Q**2
    gradient=lambda f:S.Matrix([S.diff(f,v) for v in variables])
    beta=(r*T-k*Delta-8)*gradient(Delta)-Q*gradient(T)/2
    assert all(S.expand(v)==0 for v in pfaffians(matrix)-F*beta)
    assert all(S.cancel(v)==0 for v in gradient(h)+2*beta/Q**3)
    assert all(S.cancel(v)==0 for v in matrix*gradient(h))

    coordinates=S.Matrix([h,b,Delta,d,u])
    jacobian=coordinates.jacobian(variables)
    jacobian_det=S.factor(jacobian.det())
    assert S.cancel(jacobian_det+a*T/Q**2)==0
    H,Bb,X,D,U=S.symbols('H B X D U')
    W=H*(1+r*X)**2-16*X-(k+8*r)*X**2
    numerator=U*U+X*D*D
    inverse_a=numerator/W
    inverse={a:inverse_a,b:Bb,c:(X+Bb*Bb)/inverse_a,
             d:D,e:(U+Bb*D)/inverse_a}
    targets=[H,Bb,X,D,U]
    assert all(S.cancel(f.subs(inverse,simultaneous=True)-g)==0
               for f,g in zip(coordinates,targets))
    reverse=dict(zip(targets,coordinates))
    assert all(S.cancel(f.subs(reverse,simultaneous=True)-g)==0
               for g,f in inverse.items())
    transformed=jacobian*matrix*jacobian.T
    assert all(S.cancel(transformed[0,i])==0 for i in range(5))
    gg=2*r*b+8*s
    relative_brackets={
      (1,2):0,(1,3):-(F*d+gg*u)/2,
      (1,4):(gg*Delta*d-F*u)/2,(2,3):-Q*u,
      (2,4):Q*Delta*d,
      (3,4):(3*r*u*u+(2*r*Delta-1)*d*d)/2-a*(k*Delta+8)}
    assert all(S.cancel(transformed[i,j]-value)==0
               for (i,j),value in relative_brackets.items())
    relative_pfaffian=S.factor(transformed[1,2]*transformed[3,4]
                     -transformed[1,3]*transformed[2,4]
                     +transformed[1,4]*transformed[2,3])
    assert S.cancel(relative_pfaffian-(u*u+Delta*d*d)*Q*F/2)==0
    pf_in_new=S.factor(relative_pfaffian.subs(inverse,simultaneous=True))
    assert S.cancel(pf_in_new-numerator*(1+r*X)*(1+8*s*Bb-r*X)/2)==0
    assert S.expand(W.subs(H,0)).coeff(X,1)==-16
    assert S.cancel(h.subs(s,0)-(T+16*Delta+k*Delta**2))==0

    # A degree-two logarithmic subfield, not a rational product chart of
    # the full field.  Retain the quadratic index in every statement.
    v=u/d
    xx=(Delta+v*v)/Q
    yy=(1+4*s*v)/(1-4*s*v)
    aa=a/Q
    zz=F/Q
    log_coordinates=S.Matrix([xx,yy,aa,zz])
    log_jac=log_coordinates.jacobian(variables)
    log_brackets=log_jac*matrix*log_jac.T
    for i in range(4):
        for j in range(i+1,4):
            expected=8*s*log_coordinates[i]*log_coordinates[j] if (i,j) in ((0,1),(2,3)) else 0
            assert S.cancel(log_brackets[i,j]-expected)==0
    assert S.cancel(d*d-aa*T/xx)==0
    reversal={d:-d,e:-e}
    assert all(S.cancel(f.subs(reversal,simultaneous=True)-f)==0
               for f in [h,*log_coordinates])
    assert S.cancel(v-(yy-1)/(4*s*(yy+1)))==0
    assert S.cancel(Delta-(xx-v*v)/(1-r*xx))==0
    zero_x=S.cancel(xx.subs(s,0))
    zero_y=S.cancel(v/zero_x)
    bracket_zero=(gradient(zero_x).T*matrix.subs(s,0)*gradient(zero_y))[0]
    assert S.cancel(bracket_zero-1)==0

    return {
      'version':'v0.32','date':'2026-12-08','field':'Q(s,k)',
      'parameter_scope':'all complex (s,k), with no parameter denominator',
      'normal_family':'N(s,k)=Q_M(0,s,0,k)',
      'full_positive_fibre_model_reconstructed':True,
      'Euler_coordinates':[[i,str(v)] for i,v in sorted(row.items())],
      'full_intrinsic_Jacobi_zero':True,
      'chart_coordinates':list(map(str,variables)),
      'chart_brackets':[[i,j,str(matrix[i,j])] for i in range(5) for j in range(i+1,5)],
      'Delta':str(Delta),'T':str(T),'u':str(u),'Q':str(Q),'F':str(F),
      'all_five_Pfaffians_identity':'alpha=F*((r*T-k*Delta-8)*dDelta-Q*dT/2), r=16*s^2',
      'Casimir':str(h),'Casimir_differential_identity':'dh=-2*beta/Q^3',
      'rational_coordinates':list(map(str,coordinates)),
      'coordinate_Jacobian_determinant':str(jacobian_det),
      'inverse_W':str(W),
      'rational_inverse':[[str(v),str(f)] for v,f in inverse.items()],
      'both_rational_inverse_identities_verified':True,
      'relative_four_by_four_Pfaffian':str(pf_in_new),
      'relative_brackets_verified':True,
      'original_open':'a*T*Q*F != 0',
      'new_open':'(U^2+X*D^2)*W*(1+16*s^2*X)*(1+8*s*B-16*s^2*X) != 0',
      'full_rational_center_uses_proof':'C(h)',
      'function_field_uses_proof':'C(h)(b,Delta,d,u)',
      'leaf_list_on_displayed_open_uses_proof':'each h fibre is one nonempty rational symplectic fourfold',
      'semisimple_M_locus_uses_normal_form_proof':'h_parameter^2+e_parameter*i_parameter/2 != 0',
      's_zero_Casimir':str(S.expand(h.subs(s,0))),
      's_nonzero_logarithmic_subfield':{
        'coordinates':list(map(str,log_coordinates)),
        'only_nonzero_brackets':'{x,y}=8*s*x*y, {A,Z}=8*s*A*Z',
        'full_field_extension_degree_uses_proof':2,
        'quadratic_equation':'d^2=A*W(h,Delta)/x',
        'nontrivial_deck_involution':'(d,e) -> (-d,-e)',
        'no_Darboux_nonexistence_inferred_for_extension':True},
      's_zero_rational_Darboux_pair':list(map(str,[zero_x,zero_y])),
      'full_nilpotent_M_locus_not_exhausted_by_s_zero':True,
      'complement_and_projective_boundary_leaves_not_classified':True,
      'formal_proof_assistant_not_used':True,
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full M normal-family centre, both rational inverses, and rational symplectic leaf charts.')
