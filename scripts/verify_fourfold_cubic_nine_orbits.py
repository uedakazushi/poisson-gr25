#!/usr/bin/env python3
"""Exact generic orbit quotient of the full cubic ninefold component.

All identities use the original 56 Euler coefficients and 128 Jacobi
equations.  The open set is s*J != 0, with no exclusion on r=w/s^2.
The full stabilizer, including its finite component group, is determined
from the complete highest-term stabilizer, not from its Lie algebra alone.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

import verify_fourfold_R1_membership as R

F, L, P, Q = R.F, R.L, R.P, R.Q
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fourfold_cubic_nine_orbits.json'


def clean(row):
    return {i: S.cancel(a) for i, a in row.items() if S.cancel(a)}


def action(row, matrix):
    out = {}
    for i, a in row.items():
        for j, b in matrix[i].items():
            out[j] = out.get(j, 0)+a*b
    return clean(out)


def invariant(u, s, w, z):
    return S.expand((w-s*s)*z+s*(4*w-s*s)*u)


def shear_parameters(u, s, w, z, t):
    return (u+(w-s*s)*t/2, s, w, z+s*(s*s-4*w)*t/2)


def torus_parameters(u, s, w, z, rho):
    return (rho**5*u, rho**2*s, rho**4*w, rho**7*z)


def uniform_rank_minors(matrix, expected, parameter):
    """A unit gcd of exact minors certifies the rank for every parameter."""
    result, determinants = [], []
    for seed in [0, 1, -1, 2]:
        special = matrix.subs(parameter, seed)
        columns = list(special.rref()[1])
        assert len(columns) == expected
        rows = list(special[:, columns].T.rref()[1])
        determinant = S.factor(matrix.extract(rows, columns).det())
        assert determinant
        determinants.append(determinant)
        result.append(dict(seed=seed, rows=rows, columns=columns,
                           determinant=determinant))
        if S.Poly(S.gcd_list(determinants), parameter).degree() == 0:
            break
    assert S.Poly(S.gcd_list(determinants), parameter).degree() == 0
    return result


def compute():
    basis, span, fields = F.model()
    actions = R.euler_actions(basis, span, fields)
    original = L.reduced_rows(F.coefficient_equations(basis))
    assert len(original) == 128
    degrees = [R.V.degree(b) for b in basis]
    u, s, w, z, t = S.symbols('u s w z t')
    rho = S.symbols('rho', nonzero=True)
    family = R.cubic(u, s, w, z)
    assert not any(R.Z.G7.equations_in_coordinates(original, family))
    assert not action(family, actions[3])

    # Theta0 generates Sym^5, and is its highest-weight vector.  Its full
    # projective SL2 stabilizer is the Borel preserving the unique root of
    # the corresponding binary fifth power.  This also excludes a hidden
    # Weyl element or any other disconnected stabilizer component.
    highest = {0: S.Integer(1)}
    assert not action(highest, actions[5])
    assert action(highest, actions[6]) == {0: S.Integer(5)}
    assert action(highest, actions[7]) == {0: S.Integer(5)}
    chain = [highest]
    for _ in range(5):
        chain.append(action(chain[-1], actions[4]))
        assert chain[-1]
    assert not action(chain[-1], actions[4])
    assert L.rank([{i: Q(str(a)) for i, a in row.items()} for row in chain]) == 6

    weights = []
    for i in range(56):
        assert set(actions[6][i]) <= {i} and set(actions[7][i]) <= {i}
        assert actions[7][i].get(i, 0) == 5*(degrees[i]-2)
        weight = (actions[6][i].get(i, 0)-actions[7][i].get(i, 0))/2
        assert S.denom(weight) == 1
        weights.append(int(weight))

    def torus(row, parameter):
        return clean({i: a*parameter**weights[i] for i, a in row.items()})

    R.equal_rows(torus(family, rho), R.cubic(*torus_parameters(u, s, w, z, rho)))
    moved = R.exponential(family, actions[5], t)
    moved = R.exponential(moved, actions[2], -2*s*t)
    R.equal_rows(moved, R.cubic(*shear_parameters(u, s, w, z, t)))
    J = invariant(u, s, w, z)
    assert S.expand(invariant(*shear_parameters(u, s, w, z, t))-J) == 0
    assert S.expand(invariant(*torus_parameters(u, s, w, z, rho))-rho**11*J) == 0
    up, sp, wp, zp = shear_parameters(u, s, w, z, t)
    assert S.expand(4*sp*up+zp-(4*s*u+z-S.Rational(3, 2)*s**3*t)) == 0

    # Every automorphism carrying one displayed family point to another
    # has this form.  The quadratic coefficients force all translations
    # except the compensating c-translation and the free d-translation.
    A, B, C, D = S.symbols('A B C D')
    general = R.exponential(torus(family, rho), actions[5], t)
    for i, value in enumerate([A, B, C, D]):
        general = R.exponential(general, actions[i], value)
    quadratic = {i: a for i, a in general.items() if degrees[i] == 2 and a}
    expected_quadratic = {5: A, 8: A, 24: A, 9: B,
                          22: rho**2*s-2*B, 7: C+2*rho**2*s*t}
    R.equal_rows(quadratic, expected_quadratic)
    constrained = {i: a.subs({A: 0, B: 0, C: -2*rho**2*s*t}, simultaneous=True)
                   for i, a in general.items()}
    R.equal_rows(constrained, R.cubic(*shear_parameters(
        *torus_parameters(u, s, w, z, rho), t)))

    # The rational normalisation is valid on the entire stated open set.
    # No square roots and hence no unrecorded residual signs occur.
    t0 = 2*(4*s*u+z)/(3*s**3)
    rho0 = 3*s**5/J
    r = w/s**2
    ell = 9*s**11/J**2
    normalised = torus(R.cubic(*shear_parameters(u, s, w, z, t0)), rho0)
    normal_form = R.cubic(ell**2, ell, r*ell**2, -4*ell**3)
    R.equal_rows(normalised, normal_form)

    rr = S.symbols('r')
    ll, kk = S.symbols('ell k', nonzero=True)
    normal = R.cubic(ll**2, ll, rr*ll**2, -4*ll**3)
    scaled = {i: ll*a*ll**(-(degrees[i]-2))
              for i, a in R.cubic(1, 1, rr, -4).items()}
    R.equal_rows(normal, scaled)
    iu, iss, iw, iz = shear_parameters(ll**2/kk**5, ll/kk**2,
                                      rr*ll**2/kk**4, -4*ll**3/kk**7, -t)
    iJ = invariant(iu, iss, iw, iz)
    assert S.cancel(iJ-3*ll**5/kk**11) == 0
    assert S.cancel(iw/iss**2-rr) == 0
    assert S.cancel(9*iss**11/iJ**2-ll) == 0
    assert S.cancel(3*iss**5/iJ-kk) == 0
    assert S.cancel(2*(4*iss*iu+iz)/(3*iss**3)-t) == 0

    # The added H torus is scalar chi followed by coordinate homothety
    # chi^{-1}; it fixes Theta0 and has coefficient weights 3-degree.
    chi = S.symbols('chi', nonzero=True)
    hscaled = {i: a*chi**(3-degrees[i]) for i, a in family.items()}
    R.equal_rows(hscaled, R.cubic(chi**2*u, chi*s, chi**2*w, chi**3*z))
    assert S.expand(invariant(chi**2*u, chi*s, chi**2*w, chi**3*z)-chi**5*J) == 0
    hnormal = {i: a*ell**(-(3-degrees[i])) for i, a in normal_form.items()}
    R.equal_rows(hnormal, R.cubic(1, 1, r, -4))

    # Full residual stabilizers: s and J are both invertible on this open.
    assert S.gcd(rho**2-1, rho**11-1) == rho-1
    alpha = S.symbols('alpha')
    assert list(S.groebner([alpha-1, alpha**5*rho-1], alpha, rho)) == [alpha-1, rho-1]

    # Independent uniform orbit ranks, including r=0 and r=1.  A unit gcd
    # of exact minors proves the lower bounds at every complex parameter.
    parameter = S.symbols('r')
    representative = R.cubic(1, 1, parameter, -4)
    orbit = [action(representative, matrix) for matrix in actions]
    assert orbit[3] == {}
    matrix = lambda rows: S.Matrix([[row.get(i, 0) for row in rows] for i in range(56)])
    G = matrix(orbit)
    H = matrix(orbit+[representative])
    family_matrix = matrix(orbit+[representative,
                                 {i: S.diff(a, parameter) for i, a in representative.items()}])
    rank_certificates = {
        'G_rank_7': uniform_rank_minors(G, 7, parameter),
        'H_rank_8': uniform_rank_minors(H, 8, parameter),
        'family_plus_G_rank_9': uniform_rank_minors(family_matrix, 9, parameter),
    }
    a, b, c, d = S.symbols('a b c d')
    pfaffian = R.pfaffian_expression(basis, representative, [a, b, c, d])
    expected_pfaffian = S.Rational(3, 2)*a*a*(parameter*(a*c-(b-S.Rational(1, 2))**2)-2*a)
    assert S.expand(pfaffian-expected_pfaffian) == 0
    assert S.expand(pfaffian).coeff(a, 3).subs(c, 0) == -3
    assert not any(R.Z.G7.equations_in_coordinates(original, representative))

    return dict(
        date='2026-12-07', version='v0.23', field='Q',
        family=family, highest_SL2_chain=chain, faithful_torus_weights=weights,
        highest_stabilizer='Ga_f semidirect Gm_rho; all translations allowed',
        general_quadratic_coefficients=expected_quadratic,
        shear_parameters=shear_parameters(u, s, w, z, t),
        torus_parameters=torus_parameters(u, s, w, z, rho),
        J=J, open_condition='s*J != 0',
        normalisation=dict(shear=t0, torus=rho0),
        G_invariants=dict(r=r, scalar=ell),
        fixed_highest_normal_form=normal_form,
        quotient='A1_r times Gm_ell',
        normal_form_description='ell * Psi(1,1,r,-4), up to an actual G homothety',
        G_equivalence='r and ell agree', H_equivalence='r agrees',
        full_G_stabilizer='Ga generated by partial_d; component group trivial',
        full_H_stabilizer='Ga generated by partial_d; component group trivial',
        all_r_included=True, uniform_rank_certificates=rank_certificates,
        Pfaffian_of_H_normal_form=pfaffian,
        excluded_strata=['highest degree at most two', 's=0', 'J=0'],
        r_zero_warning='w=0 lies also in P3, hence in C10; full local scheme not determined here',
        all_128_Jacobi_identities=True,
    )


def encode(value):
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(v) for v in value]
    if isinstance(value, S.Basic):
        return str(value)
    return value


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = encode(compute())
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: full cubic-nine orbit quotient on s*J != 0; exact two invariants; '
          'all r, full Ga stabilizer with no finite component; complete coefficient identities.')
