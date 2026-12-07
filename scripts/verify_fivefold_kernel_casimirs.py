#!/usr/bin/env python3
"""Global cubic first integrals on the three new kernel components.

The complete Euler coefficients of the two already certified families are
reproduction inputs. Reconstruct their actual tensors, check all polynomial
Jacobi identities, and solve alpha = F dG - 3G dF coefficient by coefficient
over Q[a,b], with c=1. The homogeneous rescaling in the manuscript covers
c!=0. No assertion about the full field of rational Casimirs is made.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
from flint import fmpq as FQ
import sympy as S
import verify_fivefold_radical_direction as R

L, P, V = R.L, R.P, R.V
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fivefold_kernel_casimirs.json'
INPUT = ROOT / 'certificates' / 'fivefold_radical_direction.json'
BOUNDARY_INPUT = ROOT / 'certificates' / 'fivefold_kernel_boundary.json'


def flatten(form):
    return {(i, m): v for i, p in enumerate(form) for m, v in p.items()}


def polynomial_product(polynomials):
    result = {P.Z: FQ(1)}
    for p in polynomials:
        result = P.mul(result, p)
    return result


def derivative_form(f, g):
    return [P.add(P.mul(f, P.diff(g, i)),
                  P.mul(g, P.diff(f, i)), -3) for i in range(5)]


def pfaffian_form(family):
    result = {}
    for m, left in family.items():
        for n, right in family.items():
            form = []
            for i in range(5):
                a, b, c, d = [j for j in range(5) if j != i]
                p = P.add(P.mul(P.entry(left, a, b), P.entry(right, c, d)),
                          P.mul(P.entry(left, a, c), P.entry(right, b, d)), -1)
                p = P.add(p, P.mul(P.entry(left, a, d), P.entry(right, b, c)))
                form.append({ex: (-1)**i*v for ex, v in p.items()})
            R.add_parameter_polyvectors(result, {tuple(sorted(m+n)): form})
    return result


def encode_polynomial(p):
    return [[list(m), str(v)] for m, v in sorted(p.items())]


def digest(value):
    return sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def compute():
    euler, weights, constants, _ = R.W.C.chart_model()
    a, b, c, d, e = [P.variable(i) for i in range(5)]
    sections = [P.add(P.mul(a, c), P.mul(b, b), -1),
                P.add(P.mul(a, e), P.mul(b, d), -1), a,
                P.add(P.mul(b, e), P.mul(c, d), -1),
                P.add({}, c, -1), b, P.add({}, e, -1), d,
                {P.Z: FQ(1)}]
    f = P.add(P.add(sections[0], sections[5], 4), sections[8], -4)
    indices = list(combinations_with_replacement(range(9), 3))
    cubics = [polynomial_product([sections[i] for i in inds]) for inds in indices]
    section_span, derivative_span = L.Span(), L.Span()
    for i, g in enumerate(cubics):
        section_span.add(g, i)
        derivative_span.add(flatten(derivative_form(f, g)), i)
    assert (len(section_span), len(derivative_span)) == (125, 124)
    assert not derivative_form(f, polynomial_product([f, f, f]))[0]
    assert not flatten(derivative_form(f, polynomial_product([f, f, f])))

    source = json.loads(INPUT.read_text())
    families = source['full_kernel_restriction_and_new_components']['families_and_full_components']
    boundary = json.loads(BOUNDARY_INPUT.read_text())
    z_point = next(s for s in boundary['samples'] if s['name'] == 'Z_axis')
    families = list(families) + [{
        'name': 'C^{K,28}_16',
        'family_Euler_coefficients_by_parameter_monomial': [[[], z_point['Euler_coordinates']]],
    }]
    coordinates = S.symbols('A B C D E')
    sympoly = lambda p: S.Poly(sum(S.Rational(str(v))*S.prod(
        x**k for x, k in zip(coordinates, m)) for m, v in p.items()), *coordinates)
    f_poly = sympoly(f)
    results = []
    for branch, data in enumerate(families):
        family, euler_rows = {}, {}
        for monomial, encoded in data['family_Euler_coefficients_by_parameter_monomial']:
            row = {int(i): FQ(v) for i, v in encoded}
            if branch < 2:
                assert all(weights[i] == len(monomial) for i in row)
            new_monomial = tuple(i for i in monomial if i != 2)
            assert all(i in (0, 1) for i in new_monomial)
            L.accumulate(euler_rows.setdefault(new_monomial, {}), row, 1)
            R.add_parameter_polyvectors(family, {
                new_monomial: V.combine(row, euler)})
        assert not R.parameter_bracket(family, family)
        alpha = pfaffian_form(family)
        assert len(alpha) == [6, 9, 1][branch]
        potential, encoded_potential = {}, []
        for monomial, form in sorted(alpha.items()):
            remainder, solution = derivative_span.solve(flatten(form))
            assert not remainder
            g = {}
            for i, coefficient in solution.items():
                g = P.add(g, cubics[i], coefficient)
            assert derivative_form(f, g) == form
            potential[monomial] = g
            encoded_potential.append([
                list(monomial),
                [[list(indices[i]), str(v)] for i, v in sorted(solution.items())]])
        # F defines an invariant divisor for the full polynomial family.
        for q in family.values():
            for i in range(5):
                bracket = {}
                for j in range(5):
                    if i != j:
                        bracket = P.add(bracket, P.mul(P.entry(q, i, j), P.diff(f, j)))
                assert S.div(sympoly(bracket), f_poly)[1].is_zero
        # Every family point and the third component's representative
        # have rank four at the chart origin.
        origin = {monomial: [p.get(P.Z, 0) for p in form]
                  for monomial, form in alpha.items()}
        expected_origin = [0, 0, 0, 1, -1] if branch < 2 else None
        if expected_origin is not None:
            assert origin.get(()) == expected_origin
        assert any(origin.get((), []))
        assert all(not any(v) for monomial, v in origin.items() if monomial)
        # Check the kernel identity independently of the differentiation
        # solve; this proves that G/F^3 is a Casimir on F!=0.
        kernel = {}
        for m, q in family.items():
            for n, form in alpha.items():
                vector = []
                for i in range(5):
                    p = {}
                    for j in range(5):
                        if i != j:
                            p = P.add(p, P.mul(P.entry(q, i, j), form[j]))
                    vector.append(p)
                R.add_parameter_polyvectors(kernel, {tuple(sorted(m+n)): vector})
        assert not kernel
        results.append({
            'component': data['name'],
            'parameters': 'a,b; c=1' if branch < 2 else 'fixed Z_axis representative',
            'family_parameter_monomials': len(family),
            'complete_symbolic_Jacobi_identity': True,
            'Pfaffian_parameter_monomials': len(alpha),
            'cubic_potential_by_parameter_and_section_monomials': encoded_potential,
            'potential_coefficient_sha256': digest([
                [list(m), encode_polynomial(g)] for m, g in sorted(potential.items())]),
            'alpha_equals_F_dG_minus_3G_dF': True,
            'F_is_a_Poisson_divisor': True,
            'pi_alpha_zero': True,
            'alpha_at_chart_origin': list(map(str, origin[()])),
        })
    return {
        'version': '0.25', 'date': '2026-12-07', 'field': 'Q',
        'input_family_certificate': str(INPUT.relative_to(ROOT)),
        'input_boundary_certificate': str(BOUNDARY_INPUT.relative_to(ROOT)),
        'intrinsic_Euler_dimension': len(euler),
        'linear_section_order': ['AC-B^2', 'AE-BD', 'A', 'BE-CD', '-C', 'B', '-E', 'D', '1'],
        'F_at_c_one': 'AC-(B-2)^2',
        'F_at_general_c': 'c^2*(AC-B^2)+4*c*B-4',
        'global_cubic_section_dimension': len(section_span),
        'G_to_FdG_minus_3GdF_rank': len(derivative_span),
        'kernel_of_section_map': 'C*F^3',
        'families': results,
        'rational_first_integral': 'G/F^3',
        'general_c_argument': 'P(a,b,c;x)=P(a/c,b/c,1;c*x), c!=0',
        'full_rational_Casimir_field_or_connected_fibres_not_claimed': True,
    }


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2, ensure_ascii=False)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: global cubic Casimirs for three new components; full polynomial identities')


if __name__ == '__main__':
    main()
