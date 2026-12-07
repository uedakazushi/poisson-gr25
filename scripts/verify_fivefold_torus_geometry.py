#!/usr/bin/env python3
"""Logarithmic function fields and arithmetic leaves of three torus components.

All three affine lines are reconstructed independently of the saved certificate.
Full Euler Jacobi identities, rational coordinate inverses, all logarithmic
brackets and the one-dimensional kernels are checked over Q(t).  The manuscript
proves the rational-centre and analytic-leaf conclusions for every complex t.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_leaves as L

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_torus_geometry.json'


def line_row(j, t):
    point = {19:1,45:-1,52:2,62:-1,77:-6,82:4,93:1,95:-4,103:8}
    directions = [(0,1,0,1),(-1,1,0,1),(-1,3,0,1)]
    b,d,f,g = directions[j]
    delta = {45:-2*b-d+g,52:b,62:-f,77:d,82:-g,93:f,95:g}
    return {i:S.Integer(v)+t*delta.get(i,0) for i,v in point.items()}


def skew(entries):
    m = S.zeros(5)
    for i,j,v in entries:
        m[i,j],m[j,i] = v,-v
    return m


def pfaffians(m):
    out = []
    for j in range(5):
        i,k,l,n = [i for i in range(5) if i != j]
        out.append(S.factor((-1)**j*(m[i,k]*m[l,n]-m[i,l]*m[k,n]+m[i,n]*m[k,l])))
    return out


def compute():
    E,_,_,_ = L.T.R.W.C.chart_model()
    a,b,c,d,e = x = S.symbols('a b c d e')
    t = S.Symbol('t')
    y = S.symbols('y1:6')
    F = a*c-b*b
    results = []
    matrices = []
    for j in (0,1,2):
        row = line_row(j,t)
        # chart_matrix checks the full 126-direction Jacobi identity first.
        m = L.chart_matrix(row,E,x)
        matrices.append(m)
        if j == 0:
            D = t*d*e-8
            coordinates = [a,b,F,d,D]
            expected = skew([(0,1,t-8),(0,2,3*t-16),(0,3,4-t),
                             (1,3,4-t),(2,3,8-2*t),(3,4,t)])
            kernel = S.Matrix([0,16-3*t,t-8,0,t-4])
            inverse = {a:y[0],b:y[1],c:(y[2]+y[1]**2)/y[0],
                       d:y[3],e:(y[4]+8)/(t*y[3])}
            short_functions = [b,F,D]
            short_exponents = [16-3*t,t-8,t-4]
        elif j == 1:
            D = t*d*e-8
            K = b*D-c*t*d*d
            coordinates = [c,d,D,F,K]
            expected = skew([(0,1,4-2*t),(0,3,16-4*t),(0,4,8-4*t),
                             (1,2,t),(1,3,2*t-8),(1,4,2*t-4)])
            kernel = S.Matrix([0,0,0,t-2,4-t])
            ib = (y[4]+y[0]*t*y[1]**2)/y[2]
            inverse = {a:(y[3]+ib**2)/y[0],b:ib,c:y[0],d:y[1],
                       e:(y[2]+8)/(t*y[1])}
            short_functions = [F,K]
            short_exponents = [t-2,4-t]
        else:
            D = t*d*e+8
            A = a*D-b*t*d*d
            C = c*D-b*t*e*e
            H = A*C-64*b*b
            R = a*c*D-b*t*(a*e*e+c*d*d)+b*b*(t*d*e-8)
            assert S.expand(H-D*R) == 0
            coordinates = [A,b,H,d,D]
            expected = skew([(0,1,2*t-8),(0,2,6*t-16),(0,3,4-t),
                             (1,3,4-t),(2,3,8-2*t),(3,4,-t)])
            kernel = S.Matrix([0,8-3*t,t-4,0,4-t])
            ie = (y[4]-8)/(t*y[3])
            iA = (y[0]+y[1]*t*y[3]**2)/y[4]
            iC = ((y[2]+64*y[1]**2)/y[0]+y[1]*t*ie**2)/y[4]
            inverse = {a:iA,b:y[1],c:iC,d:y[3],e:ie}
            short_functions = [b,R]
            short_exponents = [8-3*t,t-4]
        jac = S.Matrix(coordinates).jacobian(x)
        transformed = jac*m*jac.T
        for i,k in combinations(range(5),2):
            assert S.cancel(transformed[i,k]-expected[i,k]*coordinates[i]*coordinates[k]) == 0
        assert all(S.cancel(v.subs(inverse,simultaneous=True)-w) == 0
                   for v,w in zip(coordinates,y))
        reverse = dict(zip(y,coordinates))
        assert all(S.cancel(inverse[v].subs(reverse,simultaneous=True)-v) == 0 for v in x)
        assert all(S.expand(v) == 0 for v in expected*kernel)
        pf = pfaffians(expected)
        pf_gcd = S.Poly(S.gcd_list([v for v in pf if v]),t).monic().as_expr()
        assert pf_gcd == t
        # An integer kernel at irrational t lies in both coefficient kernels.
        M0 = expected.subs(t,0)
        M1 = expected.diff(t)
        assert M0.col_join(M1).rank() == 5
        assert expected.rank() == 4
        # Check the reduced logarithmic one-form directly in original coordinates.
        logarithmic_form = S.Matrix([sum(k*S.diff(f,v)/f for f,k in zip(short_functions,short_exponents)) for v in x])
        assert all(S.cancel(v) == 0 for v in m*logarithmic_form)
        results.append({
            'axis':j,'component':{0:'C15_1_0T',1:'C15_n_0T',2:'C15_2_0T'}[j],
            'Euler_coordinates':[[i,str(v)] for i,v in sorted(row.items())],
            'parameter_scope':'all complex t != 0',
            'full_Euler_Jacobi_zero':True,
            'torus_coordinates':list(map(str,coordinates)),
            'rational_inverse':[[str(v),str(inverse[v])] for v in x],
            'all_logarithmic_brackets_verified':True,
            'logarithmic_matrix':[[str(expected[i,k]) for k in range(5)] for i in range(5)],
            'kernel_direction':list(map(str,kernel)),
            'four_by_four_Pfaffians':list(map(str,pf)),
            'Pfaffian_gcd_monic':str(pf_gcd),
            'constant_and_linear_coefficient_joint_rank':5,
            'Casimir_functions':list(map(str,short_functions)),
            'Casimir_exponent_direction':list(map(str,short_exponents)),
            'logarithmic_Casimir_one_form_verified':True,
            'rational_center_uses_proof':{'t_not_in_Q':'C','t_in_Q_nonzero':'C(primitive Laurent monomial)'},
            'torus_leaves_uses_proof':{'t_not_in_Q':'all leaves Zariski dense','t_in_Q_nonzero':'all leaves isomorphic to Gm^4'},
        })
    assert matrices[0].subs(t,0) == matrices[1].subs(t,0) == matrices[2].subs(t,0)
    p = matrices[0].subs(t,0)
    h = F/b**2
    assert all(S.cancel(v) == 0 for v in p*S.Matrix([S.diff(h,v) for v in x]))
    z = S.Symbol('h')
    inverse_c = (z+1)*b*b/a
    assert S.cancel(h.subs(c,inverse_c)-z) == 0
    four = p.extract([0,1,3,4],[0,1,3,4])
    assert S.factor(four.det()) == 4096*a*a*b*b
    assert p[3,4] == -8
    return {'version':'v0.30','date':'2026-12-07','field':'Q(t)',
        'families':results,
        'common_parameter_zero':{'Casimir':str(h),'rational_inverse_c':str(inverse_c),
            'relative_symplectic_determinant':str(S.factor(four.det())),
            'full_rational_center_uses_proof':'C((a*c-b^2)/b^2)',
            'dense_leaf_open_uses_proof':'Gm^2 x A2','rational_Darboux_pair':['d','-e/8']},
        'nonzero_parameters_have_no_rational_pair_with_bracket_one_uses_reference':
            'Goodearl-Launois (2011), Proposition 5.2(a), Corollary 5.3',
        'general_projective_boundary_leaves_not_classified':True,
        'full_component_exhaustiveness_not_asserted':True}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: three logarithmic fields, exact kernels, arithmetic centres and leaf models.')
