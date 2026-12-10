#!/usr/bin/env python3
"""A certified degree-eight obstruction cutting the residual three-plane.

2026-12-10 / v0.53. Only the full weight-one Macaulay block through degree
eight is needed. The new necessary ideal K6+(x0^4*x7*x8^3) has five plane
components in its reduced support. It is NOT asserted to equal the full
degree-eight initial ideal, the entire tangent cone, or the completed ideal.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_local as K

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_octics.json'
SIXTH = ROOT/'certificates/fivefold_qstar_boundary_local.json'
ORDER, TARGET = 8, 1


def monomials(degree):
    for sequence in combinations_with_replacement(range(9), degree):
        exponent = [0]*9
        for i in sequence:
            exponent[i] += 1
        yield tuple(exponent)


def target_block(polynomials):
    columns = [(d, m) for d in range(2, ORDER+1) for m in monomials(d)
               if K.weight(m) == TARGET]
    columns.sort()
    indices = {key: i for i, key in enumerate(columns)}
    assert len(columns) == 720
    multipliers = {}
    for d in range(ORDER-1):
        for m in monomials(d):
            multipliers.setdefault((d, K.weight(m)), []).append(m)
    rows = []
    for polynomial in polynomials.values():
        terms = {(sum(m), tuple(m)): c for m, c in polynomial.to_dict().items()}
        if not terms:
            continue
        weights = {K.weight(m) for _, m in terms}
        assert len(weights) == 1
        weight = weights.pop()
        minimum = min(terms)[0]
        for d in range(ORDER-minimum+1):
            for multiplier in multipliers.get((d, TARGET-weight), []):
                row = {(degree+d, tuple(a+b for a, b in zip(m, multiplier))): c
                       for (degree, m), c in terms.items() if degree+d <= ORDER}
                if row:
                    rows.append(row)
    matrix = flint.fmpq_mat(len(rows), len(columns))
    for i, row in enumerate(rows):
        for key, c in row.items():
            matrix[i, indices[key]] = c
    reduced, rank = matrix.rref()
    assert rank == 656
    result = [{columns[j]: reduced[i, j] for j in range(len(columns)) if reduced[i, j]}
              for i in range(rank)]
    return result, len(rows), len(columns), rank


def compute():
    K.ORDER = ORDER
    E, base, derivative, normals = K.normal_model()
    polynomials, statistics = K.truncated_obstructions(E, derivative, normals)
    rows, row_count, column_count, rank = target_block(polynomials)
    x = S.symbols('x0:9')
    old = json.loads(SIXTH.read_text())
    old_polynomials = [S.sympify(f) for values in old['minimal_initial_generators_by_degree'].values()
                       for f in values]
    assert len(old_polynomials) == 37
    gb = S.groebner(old_polynomials, *x, order='grevlex', domain=S.QQ)
    new = x[0]**4*x[7]*x[8]**3
    witness = None
    for row in rows:
        if min(row)[0] != ORDER:
            continue
        leading = S.expand(sum(S.Rational(str(c))*S.prod(v**e for v, e in zip(x, m))
                               for (d, m), c in row.items() if d == ORDER))
        remainder = gb.reduce(leading)[1]
        if remainder and S.cancel(remainder/new).is_Rational:
            coefficient = S.cancel(remainder/new)
            witness = S.expand(leading/coefficient)
            assert gb.reduce(witness-new)[1] == 0
            break
    assert witness is not None
    p, a, b = [list(map(S.sympify, ideal))
               for ideal in old['K6_geometry']['radical_linear_prime_ideals']]
    p_sub = {x[1]: 0, x[2]: 0, x[3]: 0, x[4]: 0, x[5]: 0, x[7]: -2*x[6]}
    assert S.expand(new.subs(p_sub)) == -2*x[0]**4*x[6]*x[8]**3
    assert S.groebner(a, *x).reduce(new)[1] == 0
    assert S.groebner(b, *x).reduce(new)[1] == 0
    planes = [a, b, p+[x[0]], p+[x[6]], p+[x[8]]]
    reduced_planes = [list(S.groebner(ideal, *x, order='lex', domain=S.QQ)) for ideal in planes]
    assert len({tuple(ideal) for ideal in reduced_planes}) == 5
    for ideal in reduced_planes:
        assert len(ideal) == 7 and all(S.total_degree(f) == 1 for f in ideal)
    dependencies = [Path(__file__), Path(K.__file__), Path(K.J.__file__), SIXTH]
    return {'date': '2026-12-10', 'version': '0.53', 'field': 'Q',
            'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in dependencies},
            'full126_image_rank': 104, 'normal_dimension': 9, 'orbit_dimension': 13,
            'normal_R_weights': list(K.WEIGHTS), 'ordinary_truncation_order': ORDER,
            'Kuranishi_statistics': statistics,
            'complete_Macaulay_target_weight': TARGET, 'Macaulay_rows': row_count,
            'Macaulay_columns': column_count, 'exact_rational_rank': rank,
            'homogeneous_degree_eight_witness_in_finite_ideal': str(witness),
            'witness_remainder_mod_K6': str(new),
            'new_initial_form': str(new),
            'restriction_to_previous_three_plane': str(new.subs(p_sub)),
            'necessary_ideal': 'K6+(x0^4*x7*x8^3)',
            'exact_radical_linear_primes_of_necessary_ideal': [list(map(str, ideal)) for ideal in reduced_planes],
            'necessary_support_dimension': 2, 'necessary_support_plane_count': 5,
            'full_tangent_cone_support_contained_in_five_planes': True,
            'full_degree_eight_initial_ideal_claimed': False,
            'full_tangent_cone_radical_equality_claimed': False,
            'full_completed_ideal_claimed': False,
            'new_global_components_inferred_from_planes': False,
            'formal_proof_assistant_used': False}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    else:
        assert report == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: an exact degree-eight initial obstruction; necessary support is five planes of dimension two.')


if __name__ == '__main__':
    main()
