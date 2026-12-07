#!/usr/bin/env python3
"""Characteristic-zero certificates for the rank-three compatibility locus.

Reconstruct the full 126-direction weight-three model over Q.  A fixed
six-dimensional linear section gives two homogeneous Macaulay matrices:
(i) the first four equations and their Jacobian minors, and (ii) the first
four equations and 45 augmented minors.  Nonzero maximal minors modulo
32003 prove surjectivity over Q, since all denominators are prime to 32003.
The first certificate proves the necessary (2,2,2,3) complete intersection
normal and geometrically integral; the second gives compatibility-locus
dimension <=16 and full Poisson local dimension <=29.  The manuscript
supplies the projective-dimension and ordinary-initial-form arguments.

Ordinary verification rebuilds all polynomials and two square matrices;
it checks their nonzero determinants, not just recorded rank values.
--write finds independent Macaulay rows and regenerates the certificate.
No characteristic-zero conclusion is inferred from vanishing modulo p.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement as cwr, permutations
from pathlib import Path
import gc
import json
import time
from flint import fmpq as F, fmpq_mat, nmod_mat
import verify_fivefold_cubic_obstructions as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_rank_three.json'
PRIME = 32003
DEGREE = 10
VARIABLES = 6
PIVOT_ROWS = [5, 9, 16]
LINEAR_SECTION = [
    [-1, 0, -1, 1, -1, 1], [-1, -1, -1, -1, -1, 1],
    [1, 1, 0, 1, 0, 1], [0, 1, 0, 0, -1, -1],
    [0, 1, 0, 0, -1, 0], [-1, 0, -1, 1, -1, 0],
    [1, 0, -1, -1, 0, 0], [-1, 0, 0, 0, 0, -1],
    [-1, -1, -1, 1, -1, 1], [0, -1, -1, 0, 1, 0],
    [-1, 0, 0, 1, -1, 0], [-1, 1, 0, -1, 0, 0],
    [-1, 0, 1, 0, 1, -1], [1, 1, 1, 1, 0, 0],
    [-1, -1, -1, 0, 0, 0], [0, 0, 0, 0, 0, 0],
    [0, -1, -1, -1, 0, 1], [1, 1, -1, 0, 0, 1],
    [-1, -1, 0, 1, 1, 0], [1, 1, 1, -1, 1, 0],
    [1, -1, -1, 1, 0, 1], [1, 1, 0, 0, 1, 0]]


def add(left, right, scalar=1):
    result = dict(left)
    C.L.accumulate(result, right, scalar)
    return result


def multiply(left, right):
    return C.multiply_polynomials(left, right)


def determinant(matrix):
    result = {}
    for permutation in permutations(range(len(matrix))):
        sign = (-1)**sum(permutation[i] > permutation[j]
                        for i in range(len(permutation))
                        for j in range(i+1, len(permutation)))
        term = {(): F(sign)}
        for i, j in enumerate(permutation):
            term = multiply(term, matrix[i][j])
        result = add(result, term)
    return result


def derivative(polynomial, variable):
    result = {}
    for monomial, coefficient in polynomial.items():
        multiplicity = monomial.count(variable)
        if multiplicity:
            i = monomial.index(variable)
            result[monomial[:i]+monomial[i+1:]] = coefficient*multiplicity
    return result


def digest(polynomials):
    data = [C.encode(polynomial) for polynomial in polynomials]
    return sha256(json.dumps(data, separators=(',', ':')).encode()).hexdigest()


def reconstruct():
    old_certificate, stage = C.compute()
    assert old_certificate == json.loads(C.CERTIFICATE.read_text())
    assert fmpq_mat(LINEAR_SECTION).rank() == VARIABLES
    forms = [{(j,): F(a) for j, a in enumerate(row) if a}
             for row in LINEAR_SECTION]
    cache = {(): {(): F(1)}}

    def substitute(polynomial):
        result = {}
        for monomial, coefficient in polynomial.items():
            if monomial not in cache:
                term = {(): F(1)}
                for i in monomial:
                    term = multiply(term, forms[i])
                cache[monomial] = term
            C.L.accumulate(result, cache[monomial], coefficient)
        return result

    first = [substitute(p) for p in stage['quadrics']+[stage['pure_cubic']]]
    assert [len(next(iter(p))) for p in first] == [2, 2, 2, 3]
    jacobian = [[derivative(p, j) for j in range(VARIABLES)] for p in first]
    jacobian_minors = [determinant([[row[j] for j in columns] for row in jacobian])
                       for columns in combinations(range(VARIABLES), 4)]
    assert len(jacobian_minors) == 15
    selected = old_certificate['selected_48_rows']
    rows = [stage['raw_rows'][i] for i in selected]
    matrix, constants = [], []
    for row in rows:
        matrix.append([substitute({m[:1]: a for m, a in row.items()
                                   if len(m) == 2 and m[1] == 22+j})
                       for j in range(3)])
        constants.append(substitute({m: a for m, a in row.items() if len(m) == 3}))
    pivot = [matrix[i] for i in PIVOT_ROWS]
    delta = determinant(pivot)
    assert delta
    numerators = [determinant([
        [constants[PIVOT_ROWS[i]] if k == j else pivot[i][k] for k in range(3)]
        for i in range(3)]) for j in range(3)]
    augmented = []
    for i in range(48):
        if i in PIVOT_ROWS:
            continue
        minor = multiply(delta, constants[i])
        for j in range(3):
            minor = add(minor, multiply(matrix[i][j], numerators[j]), -1)
        augmented.append(minor)
    assert len(augmented) == 45
    assert all(p and all(len(m) == 6 for m in p) for p in augmented)
    assert all(p and all(len(m) == 5 for m in p) for p in jacobian_minors)
    # Reduction is defined over Z_(PRIME); a full-rank modular matrix then
    # has a nonzero maximal minor over Q as well.
    for p in first+jacobian_minors+augmented:
        assert all(int(a.q) % PRIME for a in p.values())
    return first+jacobian_minors, first+augmented


def macaulay_rows(polynomials):
    target = list(cwr(range(VARIABLES), DEGREE))
    index = {m: i for i, m in enumerate(target)}
    rows = []
    for generator, polynomial in enumerate(polynomials):
        degree = len(next(iter(polynomial)))
        assert all(len(m) == degree for m in polynomial)
        coefficients = [(m, int(a.p) % PRIME * pow(int(a.q), -1, PRIME) % PRIME)
                        for m, a in sorted(polynomial.items())]
        for multiplier in cwr(range(VARIABLES), DEGREE-degree):
            entries = [(index[tuple(sorted(m+multiplier))], a)
                       for m, a in coefficients if a]
            rows.append((generator, multiplier, entries))
    assert len(target) == 3003
    return target, rows


def certify(polynomials, saved=None):
    target, rows = macaulay_rows(polynomials)
    size = len(target)
    if saved is None:
        # Columns of the transpose index the original Macaulay rows.
        transpose = nmod_mat(size, len(rows), PRIME)
        for i, (_, _, entries) in enumerate(rows):
            for j, a in entries:
                transpose[j, i] = a
        _, rank = transpose.rref(inplace=True)
        assert rank == size
        selected = []
        cursor = 0
        for i in range(size):
            while not transpose[i, cursor]:
                cursor += 1
            assert transpose[i, cursor] == 1
            selected.append(cursor)
            cursor += 1
        del transpose
        gc.collect()
    else:
        selected = saved['selected_rows']
    assert len(selected) == size and sorted(set(selected)) == selected
    square = nmod_mat(size, size, PRIME)
    for i, source_row in enumerate(selected):
        for j, a in rows[source_row][2]:
            square[i, j] = a
    value = int(square.det())
    assert value
    result = {'generator_count': len(polynomials), 'generator_sha256': digest(polynomials),
              'Macaulay_degree': DEGREE, 'Macaulay_rows': len(rows),
              'Macaulay_columns': size, 'rank_mod_prime': size,
              'selected_rows': selected, 'selected_square_determinant_mod_prime': value}
    if saved is not None:
        assert result == saved
    print('Macaulay %d x %d: determinant %d modulo %d' %
          (len(rows), size, value, PRIME), flush=True)
    return result


def compute(write=False):
    start = time.monotonic()
    old = None if write else json.loads(CERTIFICATE.read_text())
    jacobian, compatibility = reconstruct()
    results = {}
    for name, polynomials in [('smooth_curve_section', jacobian),
                              ('compatibility_empty_projective_section', compatibility)]:
        results[name] = certify(polynomials, None if old is None else old[name])
        gc.collect()
    result = {'version': 'v0.25', 'date': '2026-12-07', 'field': 'Q',
              'modular_certificate_prime': PRIME,
              'linear_section_matrix_x_equals_Au': LINEAR_SECTION,
              'linear_section_rank': VARIABLES,
              'augmented_minor_pivot_rows_in_48': PIVOT_ROWS,
              'all_polynomial_denominators_prime_to_certificate_prime': True,
              'necessary_CI_degrees': [2, 2, 2, 3],
              'necessary_CI_dimension': 18, 'necessary_CI_degree': 24,
              'necessary_CI_normal_geometrically_integral_uses_manuscript_proof': True,
              'compatibility_locus_affine_dimension_upper_bound': 16,
              'full_local_dimension_upper_bound': 29,
              'bound_restores_zero_weight_three_and_orbit_ten': True,
              'full_local_components_not_exhausted': True, **results}
    if write:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+'\n')
    else:
        assert result == old
    print('PASS: normal integral necessary CI and full local dimension <=29 (%.2fs)' %
          (time.monotonic()-start), flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    compute(parser.parse_args().write)
