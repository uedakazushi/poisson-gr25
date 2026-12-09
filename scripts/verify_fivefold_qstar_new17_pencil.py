#!/usr/bin/env python3
"""Global Casimir pencil and leaf-closure charts of the new dimension-17 family.

Version 0.49, 2026-12-10.  The 126-direction Euler tensor is reconstructed,
not inferred from a proposed local normal form.  This verifier checks all
five Pfaffians, the Casimir, its homogeneous Pluecker expression, the
quadratic degeneracy divisor, the pencil discriminant, and exact equations
at both kinds of singular leaf closures.  Integrality, the small crepant
resolution, and the distinction between leaves and their closures use the
proofs in the manuscript.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_pencils as P
import verify_fivefold_constant_strata as C
import verify_fivefold_rho_leaves as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_qstar_new17_pencil.json'


def zero(f):
    return S.cancel(f) == 0


def alternating(n, entries):
    result = S.zeros(n)
    for (i, j), value in entries.items():
        result[i, j], result[j, i] = value, -value
    return result


def pfaffian4(matrix):
    return S.expand(matrix[0, 1]*matrix[2, 3]
                    - matrix[0, 2]*matrix[1, 3]
                    + matrix[0, 3]*matrix[1, 2])


def compute():
    a, b, c, d, e, u, v, h, lam = S.symbols('a b c d e u v h lambda')
    x = (a, b, c, d, e)
    E, _, _, _ = C.chart_model()
    row = P.sympy_row(P.pencil(6, 0))
    row.update({29: u, 15: 8*v, 88: v})
    matrix = R.chart_matrix(row, E, x)
    casimir = (a*c-b*b-S.Rational(1, 8))/b
    assert all(zero(f) for f in matrix*S.Matrix([S.diff(casimir, t) for t in x]))
    F = ((1-b*v)*(8*a*c-8*b*b-2*u*b-1)
         - 4*e*(d+v*(a*e-b*d)))
    factors = [8*b*c, 8*a*c+8*b*b-1, 8*a*b, 0, 0]
    for omit, f in enumerate(factors):
        indices = [i for i in range(5) if i != omit]
        assert zero(pfaffian4(matrix.extract(indices, indices))-F*f)
    assert S.gcd_list(factors[:3]) == 1

    chart = S.Matrix([[a, b], [b, c], [d, e], [1, 0], [0, 1]])
    pl = {(i, j): S.expand(chart.extract([i, j], [0, 1]).det())
          for i in range(5) for j in range(i+1, 5)}
    assert zero(casimir-(pl[3, 4]/8-pl[0, 1])/pl[0, 3])
    homogeneous = ((pl[3, 4]+v*pl[0, 3])
                   *(8*pl[0, 1]+2*u*pl[0, 3]-pl[3, 4])
                   + 4*pl[2, 3]*(pl[2, 4]+v*pl[0, 2]))
    assert zero(homogeneous-F)
    # For every fixed u,v, F is primitive and linear in c,d.  At v=0 its
    # coefficients have gcd 1.  At v!=0 a common divisor would divide
    # bv-1, but its constant coefficient modulo that factor is -4va e^2.
    poly = S.Poly(F, c, d)
    assert poly.total_degree() == 1
    lc_c = S.diff(F, c)
    lc_d = S.diff(F, d)
    constant = F.subs({c: 0, d: 0})
    assert zero(lc_c-8*a*(1-b*v))
    assert zero(lc_d+4*e*(1-b*v))
    assert zero(constant.subs(b, 1/v)+4*v*a*e*e)
    # On the boundary point K wedge (e3+e4), the homogeneous quadric is 4.
    boundary = {(i, j): S.Integer(0) for i, j in pl}
    boundary[2, 3] = boundary[2, 4] = S.Integer(1)
    boundary_value = ((boundary[3, 4]+v*boundary[0, 3])
                      *(8*boundary[0, 1]+2*u*boundary[0, 3]-boundary[3, 4])
                      + 4*boundary[2, 3]*(boundary[2, 4]+v*boundary[0, 2]))
    assert boundary_value == 4

    # The symplectic quotient is ordered (e0,e1,e3,e4).
    omega = alternating(4, {(0, 2): 1, (1, 3): 1})
    beta = alternating(4, {(0, 1): 1, (0, 2): h,
                           (2, 3): -S.Rational(1, 8)})
    pf = S.factor(pfaffian4(beta-lam*omega))
    assert zero(pf+lam*lam-h*lam+S.Rational(1, 8))
    T = omega.inv()*beta
    assert all(zero(f) for f in T*T-h*T+S.eye(4)/8)
    critical = S.sqrt(2)/2
    for value in [critical, -critical]:
        nil = T.subs(h, value)-S.eye(4)*value/2
        assert nil.rank() == 2 and nil*nil == S.zeros(4)
    beta_infinity = alternating(4, {(0, 2): 1})
    assert zero(pfaffian4(beta_infinity-lam*omega)-lam*(1-lam))
    q, r, s, t = S.symbols('q r s t')
    Qh = q*q-h*q*r+r*r/8+s*t
    gram = S.hessian(Qh, (q, r, s, t))/2
    assert zero(gram.det()-(2*h*h-1)/32)

    # Generic member: V=K + W+ + W-, omega+ and omega- separately vanish.
    yy, pp, qq, rr, ss, xx = S.symbols('y p q r s x')
    generic_chart = S.Matrix([[1, 0], [0, 1], [xx, yy], [pp, rr], [qq, ss]])
    plus = alternating(5, {(1, 2): 1})
    minus = alternating(5, {(3, 4): 1})
    g1 = S.expand((generic_chart.T*plus*generic_chart)[0, 1])
    g2 = S.expand((generic_chart.T*minus*generic_chart)[0, 1])
    assert g1 == -xx and g2 == pp*ss-qq*rr

    # Double-root member: coordinates K,b1,a1,a2,b2 near K+b1.
    special_chart = S.Matrix([[1, 0], [0, 1], [xx, pp], [yy, qq], [ss, rr]])
    os = alternating(5, {(2, 1): 1, (3, 4): 1})
    bs = alternating(5, {(2, 3): 1})
    s1 = S.expand((special_chart.T*os*special_chart)[0, 1])
    s2 = S.expand((special_chart.T*bs*special_chart)[0, 1])
    assert s1 == xx+yy*rr-ss*qq and s2 == xx*qq-yy*pp
    eliminated = S.expand(s2.subs(xx, ss*qq-yy*rr))
    Pnew = S.Symbol('P')
    assert S.expand(eliminated.subs(pp, Pnew-rr*qq)) == ss*qq*qq-yy*Pnew

    return {
        'date': '2026-12-10', 'version': 'v0.49', 'field': 'Q',
        'all_126_Euler_tensor_reconstructed': True,
        'Casimir': str(casimir),
        'Pluecker_Casimir': '(p34/8-p01)/p03',
        'degeneracy_quadric': '(p34+v*p03)*(8*p01+2*u*p03-p34)+4*p23*(p24+v*p02)',
        'affine_common_factor': str(S.expand(F)),
        'Pfaffian_factors_in_omitted_index_order': list(map(str, factors)),
        'all_parameter_irreducibility_proof_inputs': {
            'coefficient_c': str(lc_c), 'coefficient_d': str(lc_d),
            'constant_at_b_inverse_v': str(S.factor(constant.subs(b, 1/v))),
            'boundary_value_no_extra_divisor': str(boundary_value)},
        'quotient_quadric': str(Qh),
        'quotient_quadric_Gram_determinant': str(S.factor(gram.det())),
        'alternating_pencil_Pfaffian': str(pf),
        'selfadjoint_quadratic_identity': 'T^2-h*T+I/8=0',
        'both_double_root_nilpotents_rank_two_square_zero': True,
        'infinity_has_distinct_pencil_roots': True,
        'generic_closed_orbit_local_equations': [str(g1), str(g2)],
        'special_closed_orbit_local_equations': [str(s1), str(s2)],
        'special_eliminated_equation': 'y*P-z*q^2',
        'geometric_conclusions_require_manuscript_proofs': True,
    }


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: new17 global Casimir pencil, degeneracy divisor, and all leaf-closure charts')


if __name__ == '__main__':
    main()
