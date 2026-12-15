#!/usr/bin/env python3
"""Root-kernel subtorus on Gr(2,5): exact SL(2) rank-one reduction."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations, combinations_with_replacement as cwr
import json
import subprocess
from pathlib import Path

from flint import fmpq_mat
import sympy as S

import polyvectors as P

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_torus_root.json"
TAIL = range(2, 5)


def wedge(i, j, k, l):
    return P.wedge(P.vf(i, j), P.vf(k, l))


def lower(q):
    # d/dt of pushforward by exp(t E_21), in 1-based notation.
    return [{m: -c for m, c in p.items()} for p in P.lie_derivative(P.vf(1, 0), q)]


def basis():
    top = [wedge(0, 1, i, i) for i in TAIL] + [wedge(0, i, i, 1) for i in TAIL]
    mid = list(map(lower, top))
    bot = list(map(lower, mid))
    roots = [wedge(i, j, j, i) for i, j in combinations(TAIL, 2)]
    cartan = [wedge(i, i, j, j) for i, j in combinations(TAIL, 2)]
    return top, mid, bot, roots, cartan


def rows(cols):
    data = defaultdict(lambda: [0] * len(cols))
    for j, col in enumerate(cols):
        for k, v in col.items():
            if v:
                data[k][j] = v
    return [data[k] for k in sorted(data)]


def polynomial_rows(bivectors):
    # 2*Jacobi, on the degree two monomials in the indicated parameters.
    return rows(
        [
            {
                k: (1 if i == j else 2) * v
                for k, v in P.sparse_column(
                    P.linearized(bivectors[i], bivectors[j])
                ).items()
            }
            for i, j in cwr(range(len(bivectors)), 2)
        ]
    )


def linear_check(jac, additions):
    ranks = [fmpq_mat(jac).rank()]
    for extra in additions:
        jac = jac + extra
        ranks.append(fmpq_mat(jac).rank())
    return ranks


def form(n, *terms):
    indices = list(cwr(range(n), 2))
    row = [0] * len(indices)
    for c, i, j in terms:
        row[indices.index(tuple(sorted((i, j))))] += c
    return row


def minors(columns):
    return [
        form(24, (1, 6 * i + j, 6 * k + l), (-1, 6 * i + l, 6 * k + j))
        for i, k in combinations(range(3), 2)
        for j, l in combinations(columns, 2)
    ]


def square_tests(n):
    return [form(n, (1, i, i), (-1, 5, 5)) for i in (3, 4)]


def nil_tests():
    return (
        square_tests(9)
        + [form(9, (1, i, i)) for i in range(6, 9)]
        + [form(9, (1, 6, 7), (-1, 6, 8), (1, 7, 8))]
        + [
            form(9, (1, i, j), (-1, i, k))
            for i, (j, k) in enumerate(combinations(range(3, 6), 2), 6)
        ]
    )


def lines(mid, roots):
    data = [
        ((1, 1, 1), (1, 1, 1)),
        ((1, 1, 1), (1, 1, -1)),
        ((1, 1, 1), (1, -1, -1)),
        ((-1, 1, 1), (0, 0, 1)),
        ((1, -1, 1), (0, 1, 0)),
        ((1, 1, -1), (1, 0, 0)),
    ]
    result = []
    for sig, tau in data:
        for sign in (1, -1):
            coeffs = sig + tuple(sign * 2 * c for c in tau)
            line = [{} for _ in P.pairs]
            for c, q in zip(coeffs, mid[3:] + roots):
                line = P.badd(line, q, c)
            assert not any(P.linearized(line, line))
            assert all(not any(P.linearized(line, q)) for q in mid[:3])
            result.append(coeffs)
    assert len({tuple(c * v[0] for c in v) for v in result}) == 12
    return result


def pfaffians(top, cartan):
    x = S.symbols("x0:6")
    p, q, r, t, u, v, w = S.symbols("p q r t u v w")
    factor = (
        2
        * t
        * (p * w - q * v + r * u + t * (u - v + w))
        * x[0] ** 2
        * x[2]
        * x[4]
        * (x[2] * x[5] - x[3] * x[4])
    )
    for s in (1, -1):
        matrix = [[0] * 6 for _ in range(6)]
        for alpha, b in zip((p, q, r, s * t, t, t, u, v, w), top + cartan):
            for (i, j), entry in zip(P.pairs, b):
                for powers, value in entry.items():
                    matrix[i][j] += (
                        alpha * value * S.prod(z**a for z, a in zip(x, powers))
                    )
                matrix[j][i] = -matrix[i][j]
        assert S.expand(P.pfaffian(matrix) - (0 if s == 1 else factor)) == 0
    return ["0", str(factor)]


def scheme(jac, toric_lines):
    # Omit the three free Cartan coordinates. The factors below lie in Q[x0,...,x20].
    def polys(rows):
        return ",\n".join(
            "+".join(
                f"({c})*x{i}*x{j}" for c, (i, j) in zip(row, cwr(range(24), 2)) if c
            )
            for row in rows
        )

    assert all(j < 21 for row in jac for c, (i, j) in zip(row, cwr(range(24), 2)) if c)
    program = [
        "ring r=0,(" + ",".join(f"x{i}" for i in range(21)) + "),dp;",
        "option(redSB);",
        f"ideal J={polys(jac)};",
        f"ideal I={polys(minors(range(6)))};",
    ]
    for k, coeffs in enumerate(toric_lines[::2]):
        a = coeffs[:3]
        b = [c // 2 for c in coeffs[3:]]
        i = b.index(1)
        equations = [f"x{j+18}-({b[j]})*x{i+18}" for j in range(3) if i != j]
        equations += [
            f"x{j+u+3}-({a[0]*a[j]})*x{u+3}" for u in (0, 6, 12) for j in (1, 2)
        ]
        # -det(a E_12 + b H - 2 c E_21) = b^2 - 2ac.
        equations += [f"x{i+18}^2-4*x9^2+8*x3*x15"]
        program.append(f"ideal P{k}=I," + ",".join(equations) + ";")
    program += [
        "ideal A=intersect(P0,P1,P2,P3,P4,P5);",
        "ideal K=std(J);ideal L=std(J+I);",
        'if(size(reduce(A,L))!=0){"FAIL";}',
        'if(size(reduce(L,std(A)))!=0){"FAIL";}',
        '"HILBERT";hilb(K,1);hilb(L,1);"DONE";quit;',
    ]
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(program),
        text=True,
        capture_output=True,
        check=True,
    )
    log = proc.stdout + proc.stderr
    assert "DONE" in log and not any(
        s in log for s in ("FAIL", "?", "error", "halt")
    ), log[-500:]
    h = [
        list(map(int, s.split(",")))
        for s in log.split("HILBERT")[1].split("DONE")[0].splitlines()
        if s.strip()
    ]
    assert len(h) == 2
    t = S.Symbol("t")
    unreduced, reduced = [sum(a * t**i for i, a in enumerate(row)) for row in h]
    assert (
        S.expand(
            reduced - (1 + 15 * t + 50 * t**2 + 45 * t**3 + 9 * t**4) * (1 - t) ** 15
        )
        == 0
    )
    assert S.expand(unreduced - reduced - 9 * t**2 * (1 + t) * (1 - t) ** 21) == 0
    return dict(both_containments=True, hilbert_numerators_over_21_variables=h)


def verify():
    top, mid, bot, roots, cartan = basis()
    all_biv = top + mid + bot + roots + cartan
    assert fmpq_mat(rows([P.sparse_column(q) for q in all_biv])).rank() == 24
    highest = linear_check(polynomial_rows(top), [square_tests(6)])
    assert highest == [2, 2]
    jac = polynomial_rows(all_biv)
    # After permuting the three tail indices, the last two columns coincide.
    repeated = [form(24, (1, i + 4, 20), (-1, i + 5, 20)) for i in (0, 6, 12)]
    enlarged = linear_check(jac, [minors(range(3, 6)), repeated, minors(range(6))])
    assert enlarged == [61, 67, 70, 70]
    nil = linear_check(polynomial_rows(top + roots), [nil_tests()])
    assert nil == [9, 9] and fmpq_mat(nil_tests()).rank() == 9
    toric_lines = lines(mid, roots)
    return dict(
        scheme=scheme(jac, toric_lines),
        date="2026-12-15",
        field="Q",
        basis_rank=24,
        highest_ranks=highest,
        jacobi_quadrics_shape=[len(jac), len(jac[0])],
        ranks_before_after_last_minors_repeated_and_all_minors=enlarged,
        nilpotent_ranks=nil,
        toric_lines=toric_lines,
        nilpotent_pfaffians=pfaffians(top, cartan),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(data)
    assert DEST.read_text() == data
    print("PASS: root-kernel reduction, six pairs of lines, and nilpotent Pfaffians.")
