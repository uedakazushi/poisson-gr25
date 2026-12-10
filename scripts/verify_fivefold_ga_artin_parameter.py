#!/usr/bin/env python3
"""Certify birational recovery of the Ga Artin parameter from its invariants.

2026-12-11 / v0.60. Exact arithmetic in Q(a) reconstructs both rational
invariants from the existing relative relation matrix. Their degrees 132
and 199 are coprime. A resultant at a=2 defines an explicit nonempty open
where abstract Artin algebra isomorphism is precisely parameter equality.
No extension of the full Poisson local model to special parameters is made.
"""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path
import json
import sympy as S
from flint import fmpq, nmod_poly

# Reuse only the existing exact one-variable rational arithmetic, not a
# fourfold mathematical result. No sampled interpolation is used.
from verify_fourfold_cubic_nine_local import RF

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT/'certificates/fivefold_qstar_negative_local.json'
SAMPLES = ROOT/'certificates/fivefold_ga_artin_invariants.json'
CERTIFICATE = ROOT/'certificates/fivefold_ga_artin_parameter.json'
a = S.Symbol('a')


def parse(value):
    n, d = S.fraction(S.sympify(value, locals={'a': a}))
    def coefficients(p):
        return [fmpq(str(c)) for c in reversed(S.Poly(p, a).all_coeffs())]
    return RF(coefficients(n), coefficients(d))


def determinant(m):
    return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
            - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
            + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))


def invariant_functions(matrix):
    """Independent quotient arithmetic for F=x^3+A*x^2+B*x+C."""
    assert matrix[0][:3] == [RF(1), RF(0), RF(0)]
    assert matrix[1][:3] == [RF(0), RF(1), RF(0)]
    assert matrix[2][:3] == [RF(0), RF(0), RF(1)]
    A, B, C = matrix[2][3:]

    def reduce(vector):
        vector = list(vector)
        for i in range(len(vector)-1, 2, -1):
            c = vector[i]
            vector[i-1] -= A*c
            vector[i-2] -= B*c
            vector[i-3] -= C*c
        return (vector+[RF(0)]*3)[:3]

    def multiply(u, v):
        result = [RF(0) for _ in range(len(u)+len(v)-1)]
        for i, b in enumerate(u):
            for j, c in enumerate(v):
                result[i+j] += b*c
        return reduce(result)

    def multiplication_matrix(u):
        columns = [reduce([RF(0)]*i+list(u)) for i in range(3)]
        return [[columns[j][i] for j in range(3)] for i in range(3)]

    # Binary Hessian and T=y*p-x*q, dehomogenized by y=1.
    H = [12*A*C-4*B*B, 36*C-4*A*B, 12*B-4*A*A]
    T = reduce([-matrix[0][5], matrix[1][5]-matrix[0][4],
                matrix[1][4]-matrix[0][3], matrix[1][3]])
    h2matrix = multiplication_matrix(multiply(H, H))
    denominator = determinant(h2matrix)
    assert denominator
    rho = []
    for j in range(3):
        replaced = [row[:] for row in h2matrix]
        for i in range(3):
            replaced[i][j] = T[i]
        rho.append(determinant(replaced)/denominator)
    assert multiply(multiply(H, H), rho) == T
    M = multiplication_matrix(rho)
    s1 = sum(M[i][i] for i in range(3))
    s2 = sum(M[i][i]*M[j][j]-M[i][j]*M[j][i]
             for i in range(3) for j in range(i+1, 3))
    s3 = determinant(M)
    assert s1
    return s2/s1**2, s3/s1**3


def primitive_integral_pair(value):
    coefficients = value.n.coeffs()+value.d.coeffs()
    denominator = lcm(*(int(c.q) for c in coefficients))
    numbers = [int(c*denominator) for c in coefficients]
    common = gcd(*numbers)
    if value.d.leading_coefficient() < 0:
        common = -common
    return ([int(c*denominator)//common for c in value.n.coeffs()],
            [int(c*denominator)//common for c in value.d.coeffs()])


def polynomial_record(value):
    numerator, denominator = primitive_integral_pair(value)
    assert value.n.gcd(value.d).degree() == 0
    return {'numerator_degree': len(numerator)-1,
            'denominator_degree': len(denominator)-1,
            'rational_map_degree': max(len(numerator), len(denominator))-1,
            'numerator_denominator_coprime_over_Q': True,
            'primitive_integral_pair_sha256':
                sha256(json.dumps([numerator, denominator], separators=(',', ':')).encode()).hexdigest()}


def open_witness(I, J, prime=1009, parameter=2):
    """Evaluate the diagonal-removed resultant over F_prime at a=2."""
    polynomials = []
    degree_checks = []
    for value in (I, J):
        numerator, denominator = primitive_integral_pair(value)
        n, d = nmod_poly(numerator, prime), nmod_poly(denominator, prime)
        assert n.degree() == len(numerator)-1
        assert d.degree() == len(denominator)-1
        nv, dv = n(parameter), d(parameter)
        assert dv
        difference = n*dv-d*nv
        quotient, remainder = divmod(difference, nmod_poly([-parameter, 1], prime))
        assert not remainder
        polynomials.append(quotient)
        degree_checks.append({'numerator_degree': n.degree(),
                              'denominator_degree': d.degree(),
                              'diagonal_removed_difference_degree': quotient.degree(),
                              'denominator_at_parameter': int(dv)})
    f, g = polynomials
    result = int(f.resultant(g))
    assert result != 0 and f.gcd(g).degree() == 0
    return {'prime': prime, 'parameter': parameter,
            'primitive_integral_pair_convention': 'joint integer content one; denominator leading coefficient positive',
            'degree_checks': degree_checks,
            'diagonal_removed_resultant_mod_prime': result,
            'diagonal_removed_polynomials_coprime_mod_prime': True}


def compute():
    raw = INPUT.read_bytes()
    data = json.loads(raw)
    matrix = [[parse(c) for c in row]
              for row in data['relative_elimination']['weight_three_relation_matrix']]
    I, J = invariant_functions(matrix)
    records = [polynomial_record(v) for v in (I, J)]
    degrees = [r['rational_map_degree'] for r in records]
    assert degrees == [132, 199] and gcd(*degrees) == 1
    sample_raw = SAMPLES.read_bytes()
    checks = []
    for sample in json.loads(sample_raw)['samples']:
        parameter = sample['parameter']
        for key, value in (('I', I), ('J', J)):
            evaluated = value.n(parameter)/value.d(parameter)
            assert evaluated == fmpq(sample[key])
        checks.append({'parameter': parameter, 'exact_match_to_independent_Q_quotient_calculation': True})
    return {'date': '2026-12-11', 'version': 'v0.60',
            'scope': 'abstract isomorphisms of the Ga Artin family on an explicit nonempty open',
            'input_certificate': str(INPUT.relative_to(ROOT)), 'input_sha256': sha256(raw).hexdigest(),
            'sample_certificate': str(SAMPLES.relative_to(ROOT)), 'sample_sha256': sha256(sample_raw).hexdigest(),
            'arithmetic': 'exact Q(a); no interpolation or modular vanishing inference',
            'invariants_I_J': records,
            'independent_sample_checks': checks,
            'field_degree_divides_coprime_degrees': degrees,
            'C_I_J_equals_C_a': True,
            'explicit_open': 'U_alg intersect D(E), where E(a)=Res_b((NI(b)DI(a)-NI(a)DI(b))/(b-a),(NJ(b)DJ(a)-NJ(a)DJ(b))/(b-a))',
            'nonempty_open_witness': open_witness(I, J),
            'isomorphism_on_explicit_open': 'A_a is isomorphic to A_b if and only if a=b; b may be anywhere in U_alg',
            'full_Poisson_completed_ring_isomorphism_classification_claimed': False,
            'extension_of_local_model_to_excluded_parameters_claimed': False,
            'formal_proof_assistant_used': False}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print('Ga Artin parameter certificate: PASS; degrees 132/199 and explicit injectivity open.')


if __name__ == '__main__':
    main()
