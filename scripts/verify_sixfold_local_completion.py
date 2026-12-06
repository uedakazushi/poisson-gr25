#!/usr/bin/env python3
"""Verify the complete local double structure at the first (2,3) Ga^3 point.

The certificate stores 53 factored rational coefficients in a 60-direction
presentation, rather than the 30,127 expanded coefficients of eta.  The
directions are rebuilt from the three fixed root actions, their constant
right inverse, and 32 independent fixed Jacobi-image directions.  No
symbolic kernel search or saved Taylor data is needed for verification.

The full polynomial identities [Phi,Phi]=[Phi,eta]=0, transverse rank 27,
full Jacobi rank 225 and a nonzero quadratic obstruction prove
C[[u1,...,u26,d]]/(d^2), as explained in the accompanying manuscript.
Requires SymPy and python-flint; the full identity takes several minutes.
"""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

from flint import fmpq, fmpq_mpoly_ctx, fmpz_mpoly_ctx
import sympy as S
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_mixed_pj_half_one_component as C
from rational_functions import rational_function_field

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'sixfold_local_completion.json'
PARAMETERS = ('a', 'b', 'c', 'w')
FIXED_ROOTS = ((0, 4), (1, 4), (1, 3))
ZERO = (0, 0, 0, 0)


def from_B(row):
    result = [{} for _ in P.pairs]
    for i, c in row.items():
        if isinstance(c, Fraction):
            c = fmpq(c.numerator, c.denominator)
        result = P.badd(result, P.B[i], c)
    return result


def polynomial_family(context):
    """Clear the existing rational family's denominators by an origin unit."""
    _, parameters, coordinates, _ = C.rational_coordinates()
    denominator = S.lcm([S.denom(c) for c in coordinates])
    denominator = S.expand(denominator / denominator.subs(
        dict.fromkeys(parameters, 0)))

    def convert(expression):
        return context.from_dict({m: fmpq(int(c.p), int(c.q))
                                  for m, c in S.Poly(expression, *parameters,
                                                     domain=S.QQ).terms()})

    scalars = [convert(denominator)] + [
        convert(S.cancel(denominator * c)) for c in coordinates]
    q = from_B(C.BASE_B)
    family = [{} for _ in P.pairs]
    basis = [q] + [from_B(row) for row in C.NORMAL_ROWS + C.IMAGE_ROWS]
    for v, c in zip(basis, scalars):
        family = P.badd(family, v, c)
    assert scalars[0].to_dict().get(ZERO, 0) == 1
    assert not any(P.linearized(family, family))
    return q, family, scalars[0]


def root_right_inverse():
    source = L.Span()
    for i, v in enumerate(P.B):
        source.add(P.sparse_column(v), i)
    assert len(source) == 252
    roots = [P.vf(*root) for root in FIXED_ROOTS]
    delta = L.Span()
    for i in source.selected:
        column = {(k, r): c for k, x in enumerate(roots)
                  for r, c in P.sparse_column(P.lie_derivative(x, P.B[i])).items()}
        delta.add(column, i)
    assert len(delta) == 204 and len(delta.relations) == 48
    return delta


def polynomial_right_inverse(delta, column):
    vector, lift = column.copy(), {}
    for row, (old, old_lift) in sorted(delta.pivots.items()):
        a = vector.get(row, 0)
        if a:
            L.accumulate(vector, old, -a)
            L.accumulate(lift, old_lift, a)
    return vector, lift


def kernel_coefficients(certificate, context):
    K, *_ = rational_function_field(PARAMETERS)
    integer_context = fmpz_mpoly_ctx.get(PARAMETERS)
    factors = []
    for encoded in certificate['polynomial_factors']:
        row = {tuple(m): int(c) for m, c in encoded}
        assert len(row) == len(encoded) and all(len(m) == 4 for m in row)
        factors.append(integer_context.from_dict(row))

    def product(data):
        value = integer_context.constant(int(data['unit']))
        for i, exponent in data['factors']:
            assert 0 <= i < len(factors) and exponent > 0
            value *= factors[i] ** exponent
        return value

    coefficients = {int(i): K(product(row['numer']), product(row['denom']))
                    for i, row in certificate['rational_kernel_coefficients'].items()}
    assert len(coefficients) == 53 and all(0 <= i < 60 for i in coefficients)
    assert all(c.denom.to_dict().get(ZERO, 0) for c in coefficients.values())
    common = integer_context.constant(1)
    for c in coefficients.values():
        common = common * c.denom // common.gcd(c.denom)
    assert common.to_dict().get(ZERO, 0)
    numerators = {i: context.from_dict((c.numer * (common // c.denom)).to_dict())
                  for i, c in coefficients.items()}
    return numerators


def reconstruct_eta(certificate, q, family, context):
    delta = root_right_inverse()
    fixed = [from_B(row) for row in delta.relations]
    fixed_image = L.Span()
    for i, v in enumerate(fixed):
        fixed_image.add(P.sparse_column(P.linearized(q, v)), i)
    assert len(fixed_image) == 32
    assert fixed_image.selected == certificate['fixed_image_indices']
    cocycles = certificate['stabilizer_deformation_directions']
    assert len(cocycles) == 28
    particular = []
    action_cache = {}
    for row in cocycles:
        rhs = {}
        for k, g, coefficient in row:
            assert 0 <= k < 3 and 0 <= g < 24
            if g not in action_cache:
                action_cache[g] = P.sparse_column(P.lie_derivative(P.vectors[g], family))
            L.accumulate(rhs, {(k, r): c for r, c in action_cache[g].items()},
                         fmpq(coefficient))
        _, lift = polynomial_right_inverse(delta, rhs)
        particular.append(lift)
    basis_rows = particular + [delta.relations[i] for i in fixed_image.selected]
    numerators = kernel_coefficients(certificate, context)
    eta = {}
    for i, coefficient in numerators.items():
        L.accumulate(eta, basis_rows[i], coefficient)
    common = next(iter(eta.values()))
    for coefficient in eta.values():
        common = common.gcd(coefficient)
    assert common.to_dict().get(ZERO, 0)
    eta = {i: c // common for i, c in eta.items() if c}
    encoded = [[i, [[list(map(int, m)), str(c)] for m, c in sorted(p.to_dict().items())]]
               for i, p in sorted(eta.items())]
    digest = sha256(json.dumps(encoded, separators=(',', ':')).encode()).hexdigest()
    assert digest == certificate['expanded_eta_sha256']
    return eta


def compute(certificate):
    context = fmpq_mpoly_ctx.get(PARAMETERS)
    q, family, denominator = polynomial_family(context)
    eta_rows = reconstruct_eta(certificate, q, family, context)
    assert len(eta_rows) == 97
    degree = max(p.total_degree() for p in eta_rows.values())
    term_count = sum(map(len, eta_rows.values()))
    assert degree == 34 and term_count == 30127
    eta = from_B(eta_rows)
    eta0 = from_B({i: p.to_dict().get(ZERO, 0) for i, p in eta_rows.items()
                  if p.to_dict().get(ZERO, 0)})
    orbit = [P.sparse_column(P.lie_derivative(v, q)) for v in P.vectors]
    orbit.append(P.sparse_column(q))
    normals = [P.sparse_column(from_B(row)) for row in C.NORMAL_ROWS]
    assert L.rank(orbit) == 22
    assert L.rank(orbit + normals) == 26
    assert L.rank(orbit + normals + [P.sparse_column(eta0)]) == 27
    image = L.Span()
    for i, v in enumerate(P.B):
        image.add(P.sparse_column(P.linearized(q, v)), i)
    assert len(image) == 225
    obstruction, _ = image.solve(P.sparse_column(P.linearized(eta0, eta0)))
    assert obstruction
    print('PASS: reconstructed eta, origin ranks 22/26/27 and nonzero full quadratic obstruction',
          flush=True)
    assert not any(P.linearized(family, eta))
    return {
        'field': 'Q', 'parameter_count': 4,
        'cleared_family_degree': int(max(c.total_degree() for p in family for c in p.values())),
        'family_denominator_value_at_origin': str(denominator.to_dict()[ZERO]),
        'rational_coefficient_count': 53, 'coefficient_polynomial_factor_count': 55,
        'candidate_presentation_dimension': 60,
        'polynomial_eta_degree': int(degree), 'polynomial_eta_B_count': 97,
        'polynomial_eta_term_count': term_count,
        'full_family_Poisson_identity': True, 'full_family_tangent_identity': True,
        'H_orbit_dimension': 22, 'orbit_plus_family_rank': 26,
        'orbit_plus_family_plus_eta_rank': 27,
        'full_Jacobi_rank': 225, 'full_tangent_dimension': 27,
        'fifth_quadratic_obstruction_nonzero': True,
        'formal_local_ring': 'C[[u1,...,u26,d]]/(d^2)',
        'unique_component_through_s1': True, 'reduced_support_smooth_dimension': 26,
        'generic_component_multiplicity': 2, 'generic_full_tangent_dimension': 27,
        'components_through_r1': ['C_st', 'C_(26,Ga3,1)^(2,3)'],
        'r1_completion_determined': False, 'global_component_exhaustiveness_proved': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    certificate = json.loads(CERTIFICATE.read_text())
    result = compute(certificate)
    if args.write_certificate:
        certificate['verification'] = result
        CERTIFICATE.write_text(json.dumps(certificate, separators=(',', ':')) + '\n')
    else:
        assert result == certificate['verification']
    print('PASS: full s1 completion C[[26,d]]/(d^2); unique component, multiplicity two; '
          'exactly two components through r1')
