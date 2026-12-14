#!/usr/bin/env python3
"""Exact rational three-section at q30 modulo s^5 and m^9.

Keep all 222 image equations and all chart residuals. For the separate
length upper bound modulo s^6 see verify_sixfold_q30_power_six.py.
"""

from argparse import ArgumentParser
from itertools import chain, combinations_with_replacement
from math import comb
from pathlib import Path
import json

from flint import fmpq, fmpq_mat
from verify_sixfold_q30_dimension import (
    C,
    DIRECTION,
    accumulate,
    rref,
    remainder,
    digest,
)

FILE = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_q30_torsion.json"


def bracket(left, right):
    """As C.Bivector.bracket, retaining FLINT polynomials for linear combinations."""
    result = []
    for i, j, k in C.P.triples:
        value = C.ZERO
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            sign = 1 if b < c else -1
            pair = C.PAIR_INDEX[min(b, c), max(b, c)]
            da = left.derivatives[pair]
            db = right.derivatives[pair]
            for l in range(6):
                if left.matrix[a][l] and db[l]:
                    value += sign * left.matrix[a][l] * db[l]
                if right.matrix[a][l] and da[l]:
                    value += sign * right.matrix[a][l] * da[l]
        result.append(value)
    return result


def column(values):
    return {(i, m): c for i, p in enumerate(values) for m, c in p.to_dict().items()}


def truncate(pivots, degree):
    return {
        m: {u: c for u, c in row.items() if len(u) <= degree}
        for m, row in pivots.items()
        if len(m) <= degree
    }


def check_closed_cubics(pivots):
    """Initial cubic relations in F obtained by also setting s to zero."""
    rows = rref({m: c for m, c in row.items() if 4 not in m} for row in pivots.values())
    assert len(rows) == 17
    assert set(rows[0, 0, 1]) == {(0, 0, 1), (0, 3, 3), (1, 1, 1)}
    assert rows[0, 0, 1][0, 3, 3] == fmpq(-4789281523625, 7269565817722)
    assert set(rows[0, 1, 1]) == {(0, 1, 1), (1, 1, 1)}
    assert set(rows[0, 2, 2]) == {(0, 2, 2), (0, 3, 3), (1, 1, 1)}
    for i in (2, 3):
        assert rows[i, i, i] == {(i, i, i): 1}


def check_base_torsion(pivots, degree):
    """Degree d of (s-691t,x5,x6,x7)^2 (x5,x6,x7) m inside gr(M/s^5)."""
    rows = []
    # The first generator is s-691t, the other three are monomials.
    for i, j in combinations_with_replacement(range(4), 2):
        for m in combinations_with_replacement(range(5), degree - 2):
            if not set(m).intersection({1, 2, 3}):
                continue
            q = {m: 1}
            for k in (i, j):
                v = {}
                for u, c in q.items():
                    for n, h in ([(0, -691), (4, 1)] if k == 0 else [(k, 1)]):
                        b = tuple(sorted(u + (n,)))
                        v[b] = v.get(b, 0) + c * h
                q = v
            row = {}
            for u, c in q.items():
                accumulate(row, remainder(u, pivots), c)
            rows.append(row)
    assert len(rref(rows)) == {4: 10, 5: 6, 6: 3}[degree]


def compute():
    _, basis, projector, normals, _ = C.setup()
    # t, x5, x6, x7, s=u3. Impose u1=u2=u4=0.
    directions = (
        [C.combine(normals, dict(enumerate(DIRECTION)))] + normals[5:] + [normals[3]]
    )
    assert len(directions) == 5
    terms = {(i,): v for i, v in enumerate(directions)}
    words = [()] + list(terms)
    product, pivots, pairs = {}, {}, {}
    equations, corrections, coefficients = {}, {}, {}
    records = []
    hilbert = [1, 5]
    for degree in range(2, 9):
        words.extend(combinations_with_replacement(range(5), degree))
        multiples = (
            {tuple(sorted(m + (i,))): c for m, c in row.items()}
            for row in pivots.values()
            for i in range(5)
        )
        fixed = [{(4,) * 5: fmpq(1)}] if degree >= 5 else []
        old = product
        product = rref(chain(multiples, fixed))
        assert truncate(product, degree - 1) == old
        # In the quotient by m times the previous ideal and (s^5), all
        # lower coefficients agree with the preceding stage. High terms
        # of the reduction of low-degree products must still be retained.
        rhs = {}
        for m, n in combinations_with_replacement(terms, 2):
            if len(m) + len(n) > degree:
                continue
            reduced = remainder(tuple(sorted(m + n)), product)
            for u, c in reduced.items():
                if len(u) != degree:
                    continue
                if (m, n) not in pairs:
                    pairs[m, n] = bracket(terms[m], terms[n])
                    if degree == 2:
                        assert column(pairs[m, n]) == terms[m].bracket(terms[n])
                if m == n:
                    c /= 2
                if u not in rhs:
                    rhs[u] = [C.ZERO for _ in C.P.triples]
                rhs[u] = [p + c * q for p, q in zip(rhs[u], pairs[m, n])]
        for m, v in rhs.items():
            residual, lift = projector.solve(column(v))
            for key, c in residual.items():
                equations.setdefault(key, {})[m] = c
            if lift:
                corrections[m] = {i: -c for i, c in lift.items()}
        old = pivots
        pivots = rref(chain(product.values(), equations.values()))
        assert truncate(pivots, degree - 1) == old
        if degree == 3:
            check_closed_cubics(pivots)
        if 4 <= degree <= 6:
            check_base_torsion(pivots, degree)
        # Reduce the image-coordinate corrections in the actual quotient.
        lifts = {}
        for m, row in corrections.items():
            for u, c in remainder(m, pivots).items():
                accumulate(lifts.setdefault(u, {}), row, c)
        lifts = {m: row for m, row in lifts.items() if row}
        assert coefficients == {m: row for m, row in lifts.items() if len(m) < degree}
        coefficients = lifts
        for m, row in lifts.items():
            if len(m) == degree and degree < 8:
                terms[m] = C.combine(basis, row)
        free = [m for m in words if m not in pivots]
        hilbert.append(sum(len(m) == degree for m in free))
        assert len(free) == sum(hilbert) == comb(degree + 5, 5) - len(pivots)
        records.append(
            dict(
                degree=degree,
                rank_before_residuals=len(product),
                truncated_ideal_rank=len(pivots),
                rref_sha256=digest(pivots),
            )
        )
        print("degree", degree, "length", len(free), flush=True)
    assert hilbert == [1, 5, 13, 17, 20, 15, 8, 5, 1]
    assert len(free) == 85
    ranks = []
    for k in range(1, 6):
        rows = [
            remainder(m + (4,) * k, pivots) if len(m) + k <= 8 else {} for m in free
        ]
        ranks.append(fmpq_mat([[row.get(v, 0) for v in free] for row in rows]).rank())
    assert ranks == [61, 39, 23, 10, 0]
    # The rank and the final upper bound come from separate results.
    upper = json.loads(FILE.with_name("sixfold_q30_power_six.json").read_text())
    assert upper["orders"] == [3, 4, 5, 6]
    lengths = [0] + [85 - r for r in ranks]
    assert lengths[3:] == upper["stages"][-1]["lengths"][:3]
    lengths.append(lengths[-1] + 8)
    assert lengths[6] == upper["stages"][-1]["lengths"][3]
    counts = [b - a - 8 for a, b in zip(lengths, lengths[1:])]
    exponents = [
        k for k, (a, b) in enumerate(zip(counts, counts[1:]), 1) for _ in range(a - b)
    ]
    assert counts == [16, 14, 8, 5, 2, 0] and sum(exponents) == 45
    return dict(
        field="Q",
        variables=["t", "x5", "x6", "x7", "s"],
        direction=list(DIRECTION),
        stages=records,
        hilbert=hilbert,
        length=len(free),
        ranks_of_s_powers=ranks,
        generic_rank_from_multiplicity=8,
        lengths=lengths,
        torsion_exponents=exponents,
        fitting_orders_from_8_to_24=[sum(exponents[:i]) for i in range(16, -1, -1)],
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    data = compute()
    if args.write_certificate:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(FILE.read_text()) == data
    print("PASS: q30 three-section torsion exponents, total length 45")
