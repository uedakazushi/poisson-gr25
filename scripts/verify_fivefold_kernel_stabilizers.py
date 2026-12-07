#!/usr/bin/env python3
"""Explicit isotrivial normalization on the new 17-dimensional component.

Rebuild the polynomial P17 family from all 126 Euler directions.  Verify an
exact infinitesimal G-isomorphism, integrate it by explicit rational group
matrices, and normalize the three family parameters to (J,c), or J under H.
Equality of J is sufficient for the declared H-isomorphisms.  Necessity up
to finite ambiguity and the full finite stabilizer groups are NOT proved.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
from flint import fmpq as F
import verify_fivefold_radical_direction as R

W, L, P, V = R.W, R.L, R.P, R.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fivefold_kernel_stabilizers.json'


def reconstruct_family():
    E, weights, Q, lie = W.C.chart_model()
    derivative, coordinates = L.Span(), L.Span()
    for i, q in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(Q[0], q)), i)
        coordinates.add(P.sparse_column(q), i)

    def ec(q):
        remainder, row = coordinates.solve(P.sparse_column(q))
        assert not remainder
        return row

    span, orbit, normal = L.Span(), [], []
    for field in lie:
        row = ec(P.lie_derivative(field, Q[0]))
        if span.add(row, len(orbit))[0]:
            orbit.append(row)
    for q in Q[1:]:
        row = ec(q)
        assert span.add(row, len(orbit) + len(normal))[0]
        normal.append(row)
    for row in derivative.relations:
        if span.add(row, len(orbit) + len(normal))[0]:
            normal.append(row)
    N1 = [row for row in normal if W.C.C.degree(row, weights) == 1]
    N2 = [row for row in normal if W.C.C.degree(row, weights) == 2]
    assert (len(E), len(derivative), len(orbit), len(N1), len(N2)) == (
        126, 88, 10, 22, 3)
    kernel = []
    for vector in R.K_BASIS:
        row = {}
        for i, coefficient in vector.items():
            L.accumulate(row, N1[i], coefficient)
        kernel.append(row)
    pieces = {0: {(): Q[0]}, 1: {
        (i,): V.combine(row, E) for i, row in enumerate(kernel)}}
    for degree in range(2, 5):
        source = R.source_at_weight(pieces, degree)
        residual, lifts = R.residual_and_lift(derivative, source)
        assert not residual
        pieces[degree] = ({(2, 2): P.badd(
            [{} for _ in P.pairs], V.combine(N2[0], E), F(-1, 2))}
            if degree == 2 else {})
        for monomial, row in lifts.items():
            R.add_parameter_polyvectors(pieces[degree], {
                monomial: V.combine(row, E)}, -1)
    for degree in range(5, 9):
        assert not R.source_at_weight(pieces, degree)
    family = {m: q for piece in pieces.values() for m, q in piece.items()}
    assert not R.parameter_bracket(family, family)
    rows = {m: ec(q) for m, q in family.items()}
    assert all(all(weights[i] == len(m) for i in row)
               for m, row in rows.items())
    stored = json.loads((ROOT / 'certificates/fivefold_radical_direction.json').read_text())
    stored = stored['full_kernel_restriction_and_new_components'][
        'families_and_full_components'][0]['family_Euler_coefficients_by_parameter_monomial']
    assert [[list(m), W.C.C.encode(row)] for m, row in sorted(rows.items())] == stored
    return E, lie, rows


def compute():
    E, lie, rows = reconstruct_family()
    r, s, c, u = S.symbols('r s c u')
    original = [(r-c)/2, (c-s)/2, c]
    euler = {}
    for m, row in rows.items():
        for i, coefficient in row.items():
            euler[i] = euler.get(i, 0) + S.Rational(str(coefficient)) * S.prod(
                original[j] for j in m)
    euler = {i: S.expand(a) for i, a in euler.items()}
    q = V.combine(euler, E)
    coefficients = {8: r-8*c, 9: s-8*c, 10: 2*(s-8*c)/c,
                    11: 2*(r-8*c)/c, 12: (16*c-r-s)/2,
                    13: -(16*c-r-s)/2, 14: (s-r)/10}
    field = [{} for _ in range(6)]
    for i, a in coefficients.items():
        field = [P.add(p, v, a) for p, v in zip(field, lie[i])]
    target = V.combine({i: S.expand(r*(8*c-r)*S.diff(a, r)
                        - s*(8*c-s)*S.diff(a, s)) for i, a in euler.items()}, E)
    actual = P.lie_derivative(field, q)
    assert all(S.expand(c*(a.get(m, 0)-b.get(m, 0))) == 0
               for a, b in zip(target, actual) for m in a.keys() | b.keys())
    J = (8*c-r)*(8*c-s)/(r*s)
    theta = [c*s*(8*c-s), c*r*(8*c-r), r*s*(r+s-16*c)]
    assert all(S.cancel(S.diff(J, x)+8*t/(r*r*s*s)) == 0
               for x, t in zip([r, s, c], theta))
    U = S.eye(5)
    U[2, 0], U[2, 1], U[2, 3], U[2, 4] = -1, 1, 2/c, -2/c
    D = S.diag(8*c-r, s-8*c, 0, s-8*c, 8*c-r)
    B = U*D*U.inv()
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega[3, 0] = omega[4, 1] = -1
    rp = 8*c*u*r/(8*c+(u-1)*r)
    sp = 8*c*s/(8*c*u+(1-u)*s)
    lam, mu = rp/r, sp/s
    g = U*S.diag(lam, mu, 1, mu, lam)*U.inv()
    assert all(S.cancel(v) == 0 for v in g.T*omega*g-lam*mu*omega)
    assert all(S.cancel(v) == 0 for v in 8*c*u*g.diff(u)-B.subs(
        {r: rp, s: sp}, simultaneous=True)*g)
    assert g.subs(u, 1) == S.eye(5)
    assert S.cancel(8*c*u*S.diff(rp, u)-rp*(8*c-rp)) == 0
    assert S.cancel(8*c*u*S.diff(sp, u)+sp*(8*c-sp)) == 0
    assert S.cancel(J.subs({r: rp, s: sp}, simultaneous=True)-J) == 0
    normalizer = (8*c-r)/r
    assert S.cancel(rp.subs(u, normalizer)-4*c) == 0
    assert S.cancel(sp.subs(u, normalizer)-8*c/(J+1)) == 0
    # Group identity in the manuscript follows from these rational ODE
    # identities and uniqueness at u=1.  Also check full coordinate pullback
    # identities at three rational parameter values, without point sampling
    # in the fivefold itself.
    x = S.symbols('A B C D E')

    def sample_matrix(rr, ss, cc):
        point = [F(str(rr-cc))/2, F(str(cc-ss))/2, F(str(cc))]
        row = {}
        for m, v in rows.items():
            L.accumulate(row, v, R.scalar_monomial(m, point))
        b = V.combine(row, E)
        matrix = S.zeros(5)
        for (i, j), p in zip(P.pairs, b):
            if j < 5:
                matrix[i, j] = sum(S.Rational(str(a))*S.prod(
                    z**e for z, e in zip(x, m)) for m, a in p.items())
                matrix[j, i] = -matrix[i, j]
        return matrix

    samples = []
    for values in [(2, 3, 1, 2), (1, 1, 1, 7), (5, -1, 3, 2)]:
        rr, ss, cc, uu = map(S.Rational, values)
        substitutions = dict(zip([r, s, c, u], [rr, ss, cc, uu]))
        r1, s1 = rp.subs(substitutions), sp.subs(substitutions)
        l1, m1 = r1/rr, s1/ss
        A, Bb, Cc, Dd, Ee = x
        phi = S.Matrix([l1/m1*A, Bb, m1/l1*Cc,
            (Dd+A-Bb-2/cc)/m1-l1/m1*A+Bb+2/cc,
            (Ee+Bb-Cc+2/cc)/l1-Bb+m1/l1*Cc-2/cc])
        inverse = phi.jacobian(x).inv()
        transformed = inverse*sample_matrix(rr, ss, cc).subs(
            dict(zip(x, phi)), simultaneous=True)*inverse.T
        assert all(S.expand(z) == 0 for z in transformed-sample_matrix(r1, s1, cc))
        samples.append({'r_s_c_u': list(values), 'r_prime_s_prime': [str(r1), str(s1)],
                        'full_polynomial_pullback_identity': True})
    return {
        'version': 'v0.25', 'date': '2026-12-07', 'field': 'Q',
        'all_intrinsic_Euler_directions_reconstructed': 126,
        'P17_reconstructed_from_finite_image_elimination': True,
        'full_polynomial_Jacobi_identity': True,
        'family_coordinates': ['a=(r-c)/2', 'b=(c-s)/2', 'c=c'],
        'isotrivial_vector_field': ['r*(8*c-r)', '-s*(8*c-s)', '0'],
        'Lie_coefficients_in_existing_order': {str(i): str(a) for i, a in coefficients.items()},
        'exact_symbolic_infinitesimal_identity': True,
        'J': str(J), 'theta': list(map(str, theta)), 'theta_equals_minus_r2s2_dJ_over_8': True,
        'U': [[str(a) for a in row] for row in U.tolist()],
        'r_prime': str(rp), 's_prime': str(sp),
        'g': 'U*diag(r_prime/r,s_prime/s,1,s_prime/s,r_prime/r)*U^-1',
        'g_preserves_odd_symplectic_form_up_to_scalar': True,
        'rational_group_ODE_and_initial_condition_checked': True,
        'full_finite_group_identity_proved_by_ODE_uniqueness_in_manuscript': True,
        'direct_full_polynomial_checks': samples,
        'normalization_open': 'c*r*s*(8*c-r)*(J+1)!=0',
        'normalizing_u': str(normalizer),
        'G_normal_family_r_s_c': ['4*c', '8*c/(J+1)', 'c'],
        'H_normal_family_r_s_c': ['4', '8/(J+1)', '1'],
        'equal_J_c_sufficient_for_G_isomorphism_on_open': True,
        'equal_J_sufficient_for_H_isomorphism_on_open': True,
        'J_not_claimed_complete_moduli_invariant': True,
        'full_finite_stabilizer_groups_not_determined': True,
    }


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print('PASS: exact P17 isotrivial normalization; full finite stabilizers remain open')


if __name__ == '__main__':
    main()
