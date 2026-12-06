#!/usr/bin/env python3
"""Complete the order-four initial ideal at the full eight-normal q30 slice.

The earlier verifier uses constant combinations of projected Jacobi rows.
Here their truncated polynomial multiples are included until closure.  This
computes the complete image of the formal ideal in m^2/m^5, hence every
initial form of order at most four.  No normal variable is set to zero.

The resulting Hilbert function is (1,8,34,96,214); its order-four initial
ideal still has radical (x5,x6,x7).  Thus equations of these orders alone
cannot improve the known local dimension bound 26 <= dim <= 27.
Requires python-flint and SymPy; no saved Taylor arrays are input.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from flint import fmpq
import sympy as S
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_mixed_pj_seventh_probe as Q

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'sixfold_intrinsic_step.json'


def full_rows():
    """All full-chart Kuranishi equations, truncated only in normal order."""
    q = P.badd(L.source_point(), L.J.from_B(Q.ADDITIONS))
    assert not any(P.linearized(q, q))
    image = L.Span()
    for i, b in enumerate(P.B):
        image.add(P.sparse_column(P.linearized(q, b)), i)
    assert len(image) == 222
    orbit = [P.lie_derivative(v, q) for v in P.vectors] + [q]
    tangent = L.Span()
    for i, v in enumerate(orbit):
        tangent.add(P.sparse_column(v), i)
    assert len(tangent) == 22
    order = sorted(image.relations, key=lambda r: (
        len(r), sum(abs(int(c.numerator)).bit_length() for c in r.values())))
    normals, normal_rows = [], []
    for relation in order:
        row = L.primitive(relation)
        v = L.J.from_B(row)
        if tangent.add(P.sparse_column(v), 25 + len(normals))[0]:
            normals.append(v)
            normal_rows.append(row)
    assert len(normals) == 8 and len(tangent) == 30
    assert L.rank([P.sparse_column(v) for v in orbit + normals]
                  + [P.sparse_column(P.B[i]) for i in image.selected]) == 252
    terms = {(i,): v for i, v in enumerate(normals)}
    rows = {}
    for degree in (2, 3, 4):
        old = sorted(terms.items(), key=lambda z: (len(z[0]), z[0]))
        rhs = {}
        for i, (monomial, a) in enumerate(old):
            for other, b in old[i:]:
                if len(monomial) + len(other) != degree:
                    continue
                key = tuple(sorted(monomial + other))
                L.accumulate(rhs.setdefault(key, {}),
                             P.sparse_column(P.linearized(a, b)),
                             fmpq(1, 2) if monomial == other else fmpq(1))
        for monomial, column in rhs.items():
            residual, lift = image.solve(column)
            for row, coefficient in residual.items():
                rows.setdefault(row, {})[monomial] = coefficient
            if lift:
                terms[monomial] = L.J.from_B({i: -c for i, c in lift.items()})
        print('full q30 Jacobi image elimination through order', degree,
              flush=True)
    assert len(rows) == 2241
    return rows, normal_rows


def truncated_ideal_basis(rows):
    """The exact ideal image in m^2/m^5, including all polynomial multiples."""
    pivots = {}

    def add(row):
        vector = row.copy()
        while vector:
            m = min(vector, key=lambda n: (len(n), n))
            c = vector[m]
            if m not in pivots:
                pivots[m] = {n: z / c for n, z in vector.items()}
                return pivots[m]
            L.accumulate(vector, pivots[m], -c)
        return None

    for row in rows.values():
        add(row)
    assert len(pivots) == 97
    queue = list(pivots.values())
    cursor = 0
    while cursor < len(queue):
        row = queue[cursor]
        cursor += 1
        if min(map(len, row)) == 4:
            continue
        for i in range(8):
            multiple = {tuple(sorted(m + (i,))): c
                        for m, c in row.items() if len(m) < 4}
            added = add(multiple)
            if added is not None:
                queue.append(added)
    return pivots


def summarize(rows, normal_rows):
    pivots = truncated_ideal_basis(rows)
    dimensions = Counter(map(len, pivots))
    assert dimensions == {2: 2, 3: 24, 4: 116}
    initials = [L.primitive({n: c for n, c in row.items() if len(n) == len(m)})
                for m, row in pivots.items()]
    assert all(any(i >= 5 for i in monomial)
               for p in initials for monomial in p)
    x = S.symbols('x0:8')

    def expression(row):
        return sum(c * S.prod(x[i] for i in m) for m, c in row.items())

    original = Q.initial_rows(rows)
    gb = S.groebner([expression(p) for p in original], *x,
                   order='grevlex', domain=S.QQ)
    assert len(gb.polys) == 18
    assert all(gb.reduce(expression(p))[1] == 0 for p in initials)
    for i, power in ((5, 6), (6, 3), (7, 3)):
        assert gb.reduce(x[i] ** power)[1] == 0
    hilbert = [1, 8] + [comb(7 + d, d) - dimensions[d] for d in (2, 3, 4)]
    full_hilbert = [sum(hilbert[j] * comb(21 + d - j, d - j)
                        for j in range(d + 1)) for d in range(5)]
    encoded = [Q.encode_parameter_polynomial(p) for p in initials]
    return {
        'date': '2026-12-06', 'version': 'v0.14', 'field': 'Q',
        'base_definition': 'source_point + seventh_probe.ADDITIONS',
        'normal_B': normal_rows,
        'full_Jacobi_rank': 222, 'full_tangent_dimension': 30,
        'H_orbit_dimension': 22, 'full_normal_dimension': 8,
        'raw_full_Jacobi_row_count': 2241, 'maximum_order': 4,
        'constant_combination_rank': 97, 'truncated_ideal_rank': len(pivots),
        'initial_dimensions': {str(d): dimensions[d] for d in (2, 3, 4)},
        'normal_Hilbert_function_through_four': hilbert,
        'full_Hilbert_function_through_four': full_hilbert,
        'initial_rows_sha256': sha256(json.dumps(encoded, sort_keys=True,
            separators=(',', ':')).encode()).hexdigest(),
        'all_polynomial_multiples_included_through_four': True,
        'all_initials_in_previous_initial_ideal': True,
        'initial_ideal_radical_coordinate_indices': [5, 6, 7],
        'radical_power_witnesses': {'x5': 6, 'x6': 3, 'x7': 3},
        'known_full_local_dimension_bounds': [26, 27],
        'dimension_determined': False,
        'higher_initial_forms_determined': False,
    }


def compute():
    return json.loads(json.dumps(summarize(*full_rows())))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + '\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full order-four ideal, normal Hilbert (1,8,34,96,214); '
          'radical still (x5,x6,x7), local dimension remains 26..27')
