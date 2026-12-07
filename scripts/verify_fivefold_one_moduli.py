#!/usr/bin/env python3
"""Full isomorphisms and stabilizers on the semisimple M family.

The whole positive model is reconstructed, then a polynomial shear and
SL2 covariance normalize every point with h^2+e*i/2 != 0.  Smith forms use
all 15 infinitesimal automorphisms for every complex parameter.  The full
normalizer is treated by its two components; its coefficient equations
reduce exhaustively to four exact transporter ideals, including z=0,+1,-1.
Normalizer reduction and rational-quotient descent are proved in the paper.
"""
from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path
import json
import sympy as S
import verify_fivefold_one_positive as O
from verify_fivefold_torus_moduli import smith

C, R, L, P, V, F = O.C, O.R, O.L, O.P, O.V, O.F
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_one_moduli.json'


def clean(row):
    return {i:S.factor(S.cancel(v)) for i,v in sorted(row.items()) if S.cancel(v)}


def ambient_gl2(p, radical=1):
    g = S.zeros(5)
    g[:2,:2] = p
    g[3:5,3:5] = p.inv().T
    g[2,2] = radical
    return g


def plucker_action(g):
    """Action on the nine sections, with their fixed signs and linear relation."""
    pairs = list(combinations(range(5),2))
    coords = [{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    action = S.zeros(9)
    for i,ij in enumerate(C.SECTION_PAIRS):
        for k,kl in enumerate(pairs):
            for j,v in coords[k].items():
                action[i,j] += v*g.extract(ij,kl).det()
    return action


def exterior_transform(row, action):
    indices = {v:i for i,v in enumerate(C.FOURS)}
    out = {}
    for i,coefficient in row.items():
        terms = {():S.sympify(coefficient)}
        for k in C.FOURS[i]:
            new = {}
            for inds,a in terms.items():
                for j in range(9):
                    if j in inds or not action[k,j]:
                        continue
                    ni = tuple(sorted(inds+(j,)))
                    new[ni] = new.get(ni,0)+a*action[k,j]*(-1)**sum(h>j for h in inds)
            terms = new
        for inds,a in terms.items():
            index = indices[inds]
            out[index] = out.get(index,0)+a
    return clean(out)


def transform(row, g, radical=1):
    # The Euler description has the determinant character det(g)^(-2).
    return clean({i:v/radical**2 for i,v in exterior_transform(row,plucker_action(g)).items()})


def equal_rows(left, right):
    return all(S.cancel(left.get(i,0)-right.get(i,0)) == 0 for i in set(left)|set(right))


def substitute(row, values):
    return clean({i:v.subs(values, simultaneous=True) for i,v in row.items()})


def matrix_strings(matrix):
    return [[str(v) for v in row] for row in matrix.tolist()]


def compute():
    previous, model = O.B.compute(return_model=True)
    assert previous == json.loads((ROOT/'certificates/fivefold_one_branches.json').read_text())
    e,h,i,j,k,s,z,Z,rho,lam = S.symbols('e h i j k s z Z rho lam')
    values = [0,0,0,0,-8*e,e,3*h,h,-16*i,i,0,0,j]
    family = clean(O.evaluate_model(model,values))
    # Every one of the full 125 residual generators, not a finite jet.
    for generator in model['generators']:
        value = sum(S.Rational(str(c))*S.prod(values[n] for n in mon)
                    for mon,c in generator.items()
                    if all(values[n] != 0 for n in mon))
        assert S.expand(value) == 0

    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    shear = S.eye(5)
    shear[3,0],shear[4,1] = e,2*i
    assert shear.T*omega*shear == omega
    sheared = transform(family,shear)
    equivariant = substitute(sheared,{j:k+16*e*i})
    A = S.Matrix([[-h,i],[e/2,h]])
    delta = h*h+e*i/2
    lower = S.Matrix([[-2*e*h,2*e*i],[2*e*i,4*h*i]])
    stabilizer = S.zeros(5)
    stabilizer[:2,:2] = A
    stabilizer[3:5,:2] = lower
    stabilizer[3:5,3:5] = -A.T
    expected = ambient_gl2(S.eye(2))*0
    expected[:2,:2], expected[3:5,3:5] = A,-A.T
    assert S.simplify(shear.inv()*stabilizer*shear-expected) == S.zeros(5)
    assert stabilizer**2 == delta*S.diag(1,1,0,1,1)

    # These three algebraic one-parameter subgroups generate SL2.
    u,t = S.symbols('u t', nonzero=True)
    covariance = [
        (S.Matrix([[1,u],[0,1]]), {e:e,h:h+u*e/2,i:i-2*u*h-u*u*e/2}),
        (S.Matrix([[1,0],[u,1]]), {e:e+4*u*h-2*u*u*i,h:h-u*i,i:i}),
        (S.diag(t,1/t), {e:t*t*e,h:h,i:i/(t*t)}),
    ]
    covariance_records = []
    for p,change in covariance:
        assert p.det() == 1
        assert S.simplify(p.inv()*A*p-A.subs(change,simultaneous=True)) == S.zeros(2)
        actual = transform(equivariant,ambient_gl2(p))
        wanted = substitute(equivariant,change)
        assert equal_rows(actual,wanted)
        covariance_records.append({'SL2_matrix':matrix_strings(p),
                                   'parameter_action':{str(q):str(v) for q,v in change.items()}})

    normal = substitute(family,{e:0,h:s,i:0,j:k})
    assert equal_rows(substitute(equivariant,{e:0,h:s,i:0}),normal)
    normalized = substitute(normal,{s:S.Rational(1,4),k:8*z})
    normalizer_scale = S.diag(1,1/(4*s),1,1,4*s)
    assert equal_rows(transform(normal,normalizer_scale),
                      {ii:4*s*v.subs(z,k/(128*s*s)) for ii,v in normalized.items()})

    # All parameters, including z=0,+1,-1.  Use all the Lie directions.
    bivector = V.combine(normalized,model['E'])
    assert C.exact_zero(P.linearized(bivector,bivector))
    columns = [P.sparse_column(P.lie_derivative(v,bivector)) for v in model['lie']]
    smith_records = []
    for name,extra,wanted in [('G',[],14),
                             ('H',[P.sparse_column(bivector)],15),
                             ('H_and_family',[P.sparse_column(bivector),
                                  P.sparse_column(V.combine({26:8},model['E']))],16)]:
        rank,factors = smith(columns+extra,z)
        assert rank == wanted and not factors
        smith_records.append({'action':name,'rank':rank,'nonunit_factors':[]})
    torus_weights = O.B.T.weights([-1,1,0,1,-1])
    assert all(torus_weights[ii] == 0 for ii in normalized)

    # Move this torus to diag(t,t,1,t^-1,t^-1).
    swap = S.eye(5)
    swap[1,1] = swap[4,4] = 0
    swap[4,1],swap[1,4] = 1,-1
    assert swap.T*omega*swap == omega
    central = transform(normalized,swap)
    central_weights = O.B.T.weights([1,1,0,-1,-1])
    assert all(central_weights[ii] == 0 for ii in central)
    w = S.zeros(5)
    w[2,2] = 1
    for ii in (0,1):
        w[ii,ii+3],w[ii+3,ii] = 1,-1
    assert w.T*omega*w == omega
    assert w*w == S.diag(-1,-1,1,-1,-1)

    a,b,c,d,v = S.symbols('a b c d v')
    p = S.Matrix([[a,b],[c,d]])
    determinant = a*d-b*c
    # A formal inverse-determinant first keeps exterior expansion polynomial.
    formal = S.zeros(5)
    formal[:2,:2] = p
    formal[3:5,3:5] = v*p.adjugate().T
    formal[2,2] = rho
    action = plucker_action(formal)
    normalizer_actions = []
    slope_records = []
    for outer in (0,1):
        source = transform(central,w) if outer else central
        actual = exterior_transform(source,action)
        actual = clean({ii:cc.subs(v,1/determinant)/rho**2 for ii,cc in actual.items()})
        normalizer_actions.append(actual)
        sign = -1 if outer else 1
        assert S.cancel(actual[19]+sign/S.Integer(4)) == 0
        assert S.cancel(actual[33]+(a*a-c*c)/(2*determinant)) == 0
        assert S.cancel(actual[52]+(a*b-c*d)/determinant) == 0
        assert S.cancel(actual[66]+2*a*c*(a+sign*c)**2/determinant**2) == 0
        assert S.cancel(actual[111]-2*b*d*(b+sign*d)**2/determinant**2) == 0
        # ac(a +/- c)^2=bd(b +/- d)^2=0: each nonzero column is on
        # one of these three lines.  Check every pair of those lines.
        lines = [S.Matrix([1,0]),S.Matrix([0,1]),S.Matrix([1,-sign])]
        records = []
        survivors = []
        for left,right in product(range(3),repeat=2):
            pp = S.Matrix.hstack(lines[left],lines[right])
            det = pp.det()
            cross = pp[0,0]*pp[0,1]-pp[1,0]*pp[1,1]
            records.append({'columns':[left,right],'determinant':str(det),'ab_minus_cd':str(cross)})
            if det and not cross:
                survivors.append((left,right))
        assert survivors == [(0,1),(1,0)]
        diagonal_33 = S.cancel(actual[33].subs({b:0,c:0})+S.Rational(sign,2))
        antidiagonal_33 = S.cancel(actual[33].subs({a:0,d:0})+S.Rational(sign,2))
        assert S.cancel(diagonal_33-(sign*d-a)/(2*d)) == 0
        assert S.cancel(antidiagonal_33-(sign*b-c)/(2*b)) == 0
        slope_records.append({'outer':outer,'lines':[list(map(str,q)) for q in lines],
                              'all_nine_cases':records,'survivors':['diagonal','antidiagonal'],
                              'coefficient_19_forces_lambda':sign,
                              'coefficient_33':'-(a^2-c^2)/(2*(a*d-b*c))',
                              'diagonal_remaining_coefficient':str(diagonal_33),
                              'antidiagonal_remaining_coefficient':str(antidiagonal_33),
                              'forced_column_ratios':{'a/d':sign,'c/b':sign}})

    # Coefficients 19 and 33 now determine the remaining column ratios.
    # The following are the *entire* coefficient ideals in each of the four cases.
    J = S.Matrix([[0,1],[1,0]])
    K = S.Matrix([[0,1],[-1,0]])
    D = S.diag(1,-1)
    cases = [(0,'diagonal',S.eye(2),[lam-1,rho*rho-1,Z-z]),
             (0,'antidiagonal',J,[lam-1,rho*rho-z,z*Z-1]),
             (1,'diagonal',D,[lam+1,rho*rho-z,z*Z-1]),
             (1,'antidiagonal',K,[lam+1,rho*rho-1,Z-z])]
    transporter_records = []
    for outer,label,pp,wanted in cases:
        actual = substitute(normalizer_actions[outer],dict(zip((a,b,c,d),list(pp))))
        equations = []
        for ii in sorted(set(actual)|set(central)):
            equation = S.cancel(actual.get(ii,0)-lam*S.sympify(central.get(ii,0)).subs(z,Z))
            numerator = S.fraction(equation)[0]
            if numerator:
                equations.append(numerator)
        actual_ideal = S.groebner(equations,lam,rho,Z,z,order='lex',domain=S.QQ)
        expected_ideal = S.groebner(wanted,lam,rho,Z,z,order='lex',domain=S.QQ)
        assert actual_ideal.polys == expected_ideal.polys, (outer,label,actual_ideal,expected_ideal)
        transporter_records.append({'outer':outer,'type':label,'GL2_representative':matrix_strings(pp),
                                    'entire_coefficient_ideal':[str(q.as_expr()) for q in actual_ideal.polys]})

    # Full stabilizer multiplication in the projective group, at z=+/-1.
    epsilon = S.diag(-1,-1,1,-1,-1)
    torus = S.diag(t,t,1,1/t,1/t)
    tau = w*ambient_gl2(K)
    assert tau*tau == S.eye(5)
    assert S.simplify(tau*torus*tau.inv()-torus.inv()) == S.zeros(5)
    group_records = []
    for special,root in [(1,S.Integer(1)),(-1,S.I)]:
        sigma = ambient_gl2(J,root)
        assert sigma*torus == torus*sigma
        assert tau*sigma*tau.inv() == epsilon*sigma
        if special == 1:
            assert sigma*sigma == S.eye(5)
        else:
            assert sigma*sigma == -epsilon
            split_sigma = S.diag(S.I,S.I,1,-S.I,-S.I)*sigma
            assert split_sigma*split_sigma == -S.eye(5)
            assert tau*split_sigma*tau.inv() == split_sigma
        group_records.append({'z':special,'sigma_radical':str(root),
                              'sigma_square_in_projective_G':'1' if special == 1 else 'T(-1)',
                              'tau_square':'1','tau_sigma_tau_inverse':'T(-1)*sigma'})

    return {
        'version':'v0.32','date':'2026-12-08','field':'Q',
        'exceptional_split_lift_field':'Q(i), i^2=-1',
        'parameter_scope':'every complex (e,h,i,j) with delta=h^2+e*i/2 != 0; every complex z in the normalized family',
        'full_model_reconstructed':True,'all_125_residuals_on_M_zero':True,
        'polynomial_shear':matrix_strings(shear),
        'sheared_family':{str(ii):str(cc) for ii,cc in equivariant.items()},
        'invariants_before_normalization':{'delta':'h^2+e*i/2','k':'j-16*e*i'},
        'SL2_covariance':covariance_records,
        'normal_family_N':{str(ii):str(cc) for ii,cc in normal.items()},
        'normalized_family':'P_z=N(1/4,8*z)',
        'normalization':{'s^2':'delta','alpha':'4*s','z':'(j-16*e*i)/(128*delta)'},
        'all_parameter_Smith':smith_records,
        'central_torus_conjugation':matrix_strings(swap),
        'central_torus_family':{str(ii):str(cc) for ii,cc in central.items()},
        'full_normalizer_outer_matrix':matrix_strings(w),
        'exhaustive_column_line_reduction':slope_records,
        'four_entire_transporter_ideals':transporter_records,
        'all_parameter_G_isomorphism':'alpha^2=beta^2 and (Z=z or z*Z=1)',
        'all_parameter_H_isomorphism':'Z=z or z*Z=1',
        'full_G_stabilizers':{'z_not_1_or_minus_1':'Gm','z_1_or_minus_1':'Gm x mu2'},
        'full_H_stabilizers':{
            'z_not_1_or_minus_1':'Gm semidirect mu2, inversion action',
            'z_minus_1':'(Gm semidirect mu2) x mu2',
            'z_1':'(Gm x mu2) semidirect mu2; tau(t,epsilon)=(t^-1*(-1)^epsilon,epsilon)'},
        'exceptional_group_relations':group_records,
        'rational_quotient_fields':{'G':'C(alpha^2,z+1/z)','H':'C(z+1/z)'},
        'normalizer_exhaustion_and_descent_use_manuscript_proof':True,
        'delta_zero_boundary_not_classified':True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.check:
        assert result == json.loads(CERTIFICATE.read_text())
        print('PASS fivefold_one_moduli: full normalization, all-parameter Smith, four full transporter ideals and group relations')
    else:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
        print(CERTIFICATE)
