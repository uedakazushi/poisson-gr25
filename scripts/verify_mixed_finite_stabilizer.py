#!/usr/bin/env python3
"""A 25-dimensional mixed component with finite general stabilizer.

All polynomial identities are checked over Z. The complete one-parameter
family has degree six. At its parameter zero, the G orbit has dimension
24, the orbit plus parameter derivative has dimension 25, and the full
Poisson tangent space has dimension 25. These give an actual smooth
component, without relying on a truncated obstruction calculation.

The script verifies every Jacobi coefficient, the cocharacter identity,
and the zero six-Pfaffian at parameter one. The cocharacter makes every
nonzero parameter G x G_m-equivalent, so this proves the six-Pfaffian
identity for the whole family. The four-Pfaffian at zero is nonzero.

No minimal-prime decomposition of the mixed 94-variable ideal is claimed.
Only Python's standard library and the repository's exact chart code are
used. Run --write-certificate once to regenerate the computed certificate.
"""
from argparse import ArgumentParser
from pathlib import Path
import json

import polyvectors as P
from verify_pure_twenty import exact_rank_certificate
from verify_components import minor_certificate

DEFAULT_CERTIFICATE = (Path(__file__).resolve().parents[1] / 'certificates' /
                       'mixed_finite_stabilizer.json')

# B_i is the zero-based lexicographic wedge basis specified by polyvectors.
# Q_0 is written separately in matrix units in the paper. Q_n below is the
# coefficient of t^n, not a derivative divided by an unspecified factorial.
COEFFICIENTS = [
    {45: 1, 69: 1, 222: 1, 12: -1, 239: 6, 38: 5, 17: 10,
     236: -4, 237: 6, 238: -9},
    {244: 5, 19: -22, 20: 43, 74: 15, 21: 8, 121: -135,
     60: -150, 40: -75, 120: 90, 122: 90, 119: -60, 30: 35,
     200: -20, 55: 55, 22: -12},
    {110: 525, 10: 440, 62: 330, 31: -525, 5: -1050, 131: 450,
     63: -45, 64: -120, 71: 40, 65: -420, 152: 75, 155: -225,
     201: -440, 224: 2025, 210: 2025},
    {123: 6750, 53: -6600, 143: 6600, 48: 6750, 72: -600,
     174: -16200, 179: -30375, 218: 30375, 226: -60750,
     220: -30375, 94: 30375, 260: 30375, 15: -30375},
    {133: -911250, 187: 243000, 102: 455625, 267: 455625,
     104: -455625, 128: 455625, 182: -243000, 184: 243000,
     192: -455625, 58: -455625},
    {135: 6834375, 87: -6834375, 125: -3645000,
     195: 3645000, 197: -3645000},
    {126: 54675000},
]


def zero():
    return [{} for _ in P.pairs]


def coefficient_vectors():
    vectors = []
    for row in COEFFICIENTS:
        v = zero()
        for i, c in row.items():
            v = P.badd(v, P.B[i], c)
        vectors.append(v)
    return vectors


def compute():
    # Check the B indices of the two highest-weight summands explicitly.
    assert P.gpairs[45] == (2, 3)
    assert P.gpairs[69] == (3, 7)
    family = coefficient_vectors()
    q, normal = family[:2]

    # Twice Jacobi(Phi(t)), including all coefficients through degree 12.
    for degree in range(13):
        result = [{} for _ in P.triples]
        for i in range(7):
            j = degree - i
            if 0 <= j < 7:
                result = P.badd(result, P.linearized(family[i], family[j]))
        assert not any(result), ('Jacobi coefficient', degree)

    # The Lie-derivative convention is opposite to the pushforward action.
    # g(s)=diag(1,s^3,s^6,s,s^4) gives
    #       g(s) Phi(t) = s^(-5) Phi(s^2 t).
    cocharacter = [0, 3, 6, 1, 4]
    euler = [{} for _ in range(6)]
    for i, c in enumerate(cocharacter):
        euler = [P.add(a, b, c) for a, b in zip(euler, P.vf(i, i))]
    for n, v in enumerate(family):
        assert not any(P.badd(P.lie_derivative(euler, v), v, -(5 - 2*n)))

    orbit = [P.lie_derivative(v, q) for v in P.vectors]
    orbit_certificate = exact_rank_certificate([P.sparse_column(v) for v in orbit])
    family_certificate = exact_rank_certificate(
        [P.sparse_column(v) for v in orbit + [normal]])
    jacobi_certificate = exact_rank_certificate(
        [P.sparse_column(P.linearized(q, v)) for v in P.B])
    assert orbit_certificate['rank_Q'] == 24
    assert family_certificate['rank_Q'] == 25
    assert jacobi_certificate['rank_Q'] == 227

    sample = zero()
    for v in family:
        sample = P.badd(sample, v)
    assert not P.bivector_pfaffian(sample)
    assert not P.bivector_pfaffian(q)
    point = [1, 0, 0, 1, 2, 3]
    indices = [0, 1, 2, 3]
    four_pfaffian = P.pfaffian([
        [P.evaluate(P.entry(q, i, j), point) for j in indices]
        for i in indices])
    assert four_pfaffian == -50

    # This independent nonzero minor witnesses the full-dimensional
    # G x G_m orbit at parameter one; no upper-rank inference from mod p.
    sample_orbit = [P.lie_derivative(v, sample) for v in P.vectors]
    projective_open_orbit = minor_certificate(
        [P.sparse_column(v) for v in sample_orbit + [sample]])
    assert projective_open_orbit['rank_mod_prime'] == 25

    return {
        'schema_version': 1,
        'field': 'Q',
        'parameter_degree': 6,
        'coefficient_B': [{str(i): c for i, c in sorted(row.items())}
                          for row in COEFFICIENTS],
        'jacobi_coefficient_degrees_verified': list(range(13)),
        'cocharacter': cocharacter,
        'cocharacter_bivector_weights': [-5 + 2*n for n in range(7)],
        'orbit_at_zero': orbit_certificate,
        'orbit_plus_parameter_at_zero': family_certificate,
        'jacobi_at_zero': jacobi_certificate,
        'full_tangent_dimension_at_zero': 25,
        'six_pfaffian_at_zero_is_zero': True,
        'six_pfaffian_at_one_is_zero': True,
        'four_pfaffian_at_zero': {
            'chart_point': point, 'coordinate_indices': indices,
            'value': four_pfaffian},
        'scale_plus_orbit_at_one': projective_open_orbit,
        'component_dimension': 25,
        'general_poisson_rank': 4,
        'general_affine_orbit_dimension': 24,
        'projectivization_has_dense_G_orbit': True,
        'finite_stabilizer_group_identified': False,
        'mixed_minimal_prime_decomposition_computed': False,
    }


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    # JSON normalizes tuples in the explicit minor row labels.
    normalized = json.loads(json.dumps(result))
    if args.write_certificate:
        DEFAULT_CERTIFICATE.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert normalized == json.loads(DEFAULT_CERTIFICATE.read_text())
    print('PASS: degree-six mixed family; smooth dimension 25; rank four; '
          'general orbit 24; dense projective orbit')
