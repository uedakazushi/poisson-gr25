#!/usr/bin/env python3
"""Exact logarithmic fields and arithmetic leaves of the two Sp4-torus components.

All three lines R_j(s) are reconstructed from their Euler coefficients.  The full
Jacobi identities, both rational coordinate inverses, every logarithmic bracket,
all maximal Pfaffians and the rational logarithmic kernel forms are checked over
Q(s).  The manuscript supplies the centre/leaf proof for every complex parameter.
The common parameter-zero point is checked separately, without dividing by s.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_leaves as L
from verify_fivefold_torus_geometry import skew, pfaffians


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_sp_geometry.json'


def curve_row(j, s):
    return [
        {19:-s,29:-8,45:-s,52:2*s-1,62:s,77:1-2*s,
         82:-1,93:s,95:4*s+1},
        {19:-s,29:-8,45:-s,52:2*s-1,62:s,77:1-2*s,
         82:8*s-1,93:s,95:1-4*s},
        {19:s,29:-8,45:s,52:-2*s-1,62:-s,77:2*s+1,
         82:-1,93:3*s,95:4*s+1},
    ][j]


def compute():
    E, _, _, _ = L.T.R.W.C.chart_model()
    a,b,c,d,e = variables = S.symbols('a b c d e')
    s = S.Symbol('s')
    y = S.symbols('y1:6')
    matrices = []
    families = []
    for j in range(3):
        row = curve_row(j,s)
        # This helper checks the full Euler Jacobi identity before restriction.
        matrix = L.chart_matrix(row,E,variables)
        matrices.append(matrix)
        if j == 0:
            D = s*d*e-4*b
            C = c*D-b*s*e**2
            coordinates = [a,b,C,e,D]
            expected = skew([
                (0,1,2-4*s),(0,2,6-4*s),(0,3,2),(0,4,2-4*s),
                (1,2,4*s+2),(1,3,2*s+1),(2,3,2*s+1),
                (2,4,-4*s-2),(3,4,-6*s-1),
            ])
            kernel = S.Matrix([-2*s-1,3-2*s,2*s-1,0,0])
            inverse = {a:y[0],b:y[1],c:(y[2]+s*y[1]*y[3]**2)/y[4],
                       d:(y[4]+4*y[1])/(s*y[3]),e:y[3]}
            expected_pfaffians = [8*s*k for k in kernel]
        elif j == 1:
            D = s*d*e+4*b
            A = a*D-b*s*d**2
            coordinates = [c,b,A,d,D]
            expected = skew([
                (0,1,4*s-2),(0,2,20*s-6),(0,3,8*s-2),(0,4,4*s-2),
                (1,2,12*s-2),(1,3,6*s-1),(2,3,6*s-1),
                (2,4,2-12*s),(3,4,1-10*s),
            ])
            kernel = S.Matrix([6*s-1,3-10*s,2*s-1,0,0])
            inverse = {a:(y[2]+s*y[1]*y[3]**2)/y[4],b:y[1],c:y[0],
                       d:y[3],e:(y[4]-4*y[1])/(s*y[3])}
            expected_pfaffians = [-8*s*k for k in kernel]
        else:
            D = s*d*e-4*b
            K = b*D-c*s*d**2
            coordinates = [a,c,K,d,D]
            expected = skew([
                (0,1,8*s+4),(0,2,4),(0,3,-4*s),(0,4,2),
                (1,2,-16*s-4),(1,3,-8*s-2),(1,4,-8*s-2),
                (2,3,-8*s-2),(3,4,6*s+1),
            ])
            kernel = S.Matrix([-4*s-1,-1,2*s+1,0,0])
            ib = (y[2]+s*y[1]*y[3]**2)/y[4]
            inverse = {a:y[0],b:ib,c:y[1],d:y[3],
                       e:(y[4]+4*ib)/(s*y[3])}
            expected_pfaffians = [8*s*k for k in kernel]

        jacobian = S.Matrix(coordinates).jacobian(variables)
        transformed = jacobian*matrix*jacobian.T
        for i,k in combinations(range(5),2):
            assert S.cancel(transformed[i,k]-expected[i,k]*coordinates[i]*coordinates[k]) == 0
        assert all(S.cancel(f.subs(inverse,simultaneous=True)-g) == 0
                   for f,g in zip(coordinates,y))
        reverse = dict(zip(y,coordinates))
        assert all(S.cancel(inverse[v].subs(reverse,simultaneous=True)-v) == 0
                   for v in variables)
        # Inverse denominators have only s and torus-coordinate factors.
        denominators = []
        for value in inverse.values():
            denominator = S.factor(S.cancel(value).as_numer_denom()[1])
            assert all(f in [s,*y] for f,power in S.factor_list(denominator)[1])
            denominators.append(str(denominator))
        assert all(S.expand(v) == 0 for v in expected*kernel)
        pf = pfaffians(expected)
        assert all(S.expand(v-w) == 0 for v,w in zip(pf,expected_pfaffians))
        pf_gcd = S.Poly(S.gcd_list([v for v in pf if v]),s).monic().as_expr()
        assert pf_gcd == s
        assert expected.rank() == 4
        assert expected.subs(s,0).col_join(expected.diff(s)).rank() == 5
        logarithmic_form = S.Matrix([
            sum(k*S.diff(f,v)/f for f,k in zip(coordinates[:3],kernel[:3]))
            for v in variables])
        assert all(S.cancel(v) == 0 for v in matrix*logarithmic_form)
        families.append({
            'curve':j,'component':'C15_1_0Sp' if j<2 else 'C15_2_0Sp',
            'Euler_coordinates':[[i,str(v)] for i,v in sorted(row.items())],
            'parameter_scope':'all complex s != 0',
            'full_Euler_Jacobi_zero':True,
            'torus_coordinates':list(map(str,coordinates)),
            'rational_inverse':[[str(v),str(inverse[v])] for v in variables],
            'inverse_denominators':denominators,
            'all_logarithmic_brackets_verified':True,
            'logarithmic_matrix':[[str(expected[i,k]) for k in range(5)] for i in range(5)],
            'kernel_direction':list(map(str,kernel)),
            'four_by_four_Pfaffians':list(map(str,pf)),
            'Pfaffian_gcd_monic':str(pf_gcd),
            'constant_and_linear_coefficient_joint_rank':5,
            'Casimir_functions':list(map(str,coordinates[:3])),
            'Casimir_exponent_direction':list(map(str,kernel[:3])),
            'logarithmic_Casimir_one_form_verified':True,
            'rational_center_uses_proof':{
                's_not_in_Q':'C','s_in_Q_nonzero':'C(primitive Laurent monomial)'},
            'torus_leaves_uses_proof':{
                's_not_in_Q':'all leaves Zariski dense',
                's_in_Q_nonzero':'all leaves isomorphic to Gm^4'},
        })

    assert matrices[0].subs(s,0) == matrices[1].subs(s,0) == matrices[2].subs(s,0)
    p = matrices[0].subs(s,0)
    h = a*c/b**2
    assert all(S.cancel(v) == 0 for v in p*S.Matrix([S.diff(h,v) for v in variables]))
    z = S.Symbol('h')
    inverse_c = z*b*b/a
    assert S.cancel(h.subs(c,inverse_c)-z) == 0
    four_determinant = S.factor(p.extract([0,1,3,4],[0,1,3,4]).det())
    assert four_determinant == 1024*a*a*b**4
    darboux_partner = -e/(16*b)
    assert S.cancel((p*S.Matrix([S.diff(darboux_partner,v) for v in variables]))[3]-1) == 0
    # Generic H quotient of the second component: u -> -u, q=u^2.
    phi = -s/(4*s+1)
    u = s/(2*s+1)
    assert S.cancel(u.subs(s,phi)+u) == 0
    return {
        'version':'v0.31','date':'2026-12-08','field':'Q(s)',
        'families':families,
        'common_parameter_zero':{
            'Euler_coordinates':[[i,str(S.sympify(v).subs(s,0))]
                                 for i,v in sorted(curve_row(0,s).items())
                                 if S.sympify(v).subs(s,0) != 0],
            'Casimir':str(h),'rational_inverse_c':str(inverse_c),
            'relative_symplectic_determinant':str(four_determinant),
            'full_rational_center_uses_proof':'C(a*c/b^2)',
            'dense_leaf_open_uses_proof':'Gm^2 x A2',
            'rational_Darboux_pair':['d',str(darboux_partner)],
        },
        'all_three_curves_have_generic_Poisson_rank_four_for_every_parameter':True,
        'nonzero_parameters_have_no_rational_pair_with_bracket_one_uses_reference':
            'Goodearl-Launois (2011), Proposition 5.2(a), Corollary 5.3',
        'second_component_generic_H_quotient':{
            'coordinate':str(u**2),
            'integrability_locus_in_finite_quotient_uses_proof':'squares of rational numbers',
            'interpretation_scope':'displayed family and the generic quotient; no boundary exhaustion'},
        'general_projective_boundary_leaves_not_classified':True,
        'full_component_exhaustiveness_not_asserted':True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: all three Sp4-torus lines, logarithmic fields, centres and arithmetic leaves.')
