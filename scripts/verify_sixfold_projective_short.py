#!/usr/bin/env python3
"""Determine feasible regular projective gradings on Poisson Gr(2,5).

Enumerate primitive increasing integral gradings using the determinantal
bound, then use exact rational standard bases on disjoint pivot charts.
"""

from argparse import ArgumentParser
import json
from pathlib import Path
from verify_sixfold_torus_weights import S, axis
from itertools import combinations
from math import gcd
from collections import defaultdict, Counter


def dot(w, h):
    return sum(x * y for x, y in zip(w, h))


def neg(w):
    return tuple(-i for i in w)


W = sorted(list(S) + [neg(w) for w in S])
M = {w: t for v, t in S.items() for w in (v, neg(v))}


def span(L):
    if len(L) < 4:
        return False
    a, b = L[:2]
    for i in range(2, len(L) - 1):
        v = axis(a, b, L[i])
        if any(v):
            return any(dot(w, v) for w in L[i + 1 :])
    return False


def candidates():
    # Cramer: 4x4 minors are bounded by 16, since each weight is a sum
    # of at most two roots and an incidence matrix is totally unimodular.
    # The numerator minors with one column of ones are bounded by 4*8.
    for a, b, c, d in combinations(range(1, 33), 4):
        if gcd(a, b, c, d) > 1:
            continue
        h = (0, a, b, c, d)
        tab = defaultdict(list)
        for w in W:
            z = w[1] * a + w[2] * b + w[3] * c + w[4] * d
            if 1 <= z <= 16:
                tab[z].append(w)
        for z, L in tab.items():
            if span(L):
                counts = tuple(sum(M[w] == i for w in L) for i in range(3))
                dim = dot(counts, (6, 1, 2))
                yield h, z, L, counts, dim


from itertools import combinations_with_replacement
from functools import cache
from verify_sixfold_t2_pair import field, basis, matrix, br
import polyvectors as P
import subprocess

TARGET = (
    Path(__file__).resolve().parents[1] / "certificates/sixfold_projective_short.json"
)


@cache
def basisw(w):
    if M[w]:
        return [field(pair) for pair in basis(w)]
    i, j = w.index(1), w.index(-1)
    return [P.wedge(P.vf(i, j), P.vf(k, k)) for k in range(4)] + [
        P.wedge(P.vf(i, k), P.vf(k, j))
        for k in [l for l in range(5) if l not in (i, j)][:2]
    ]


def cols(L):
    return [(w, i) for w in L for i in range(len(basisw(w)))]


@cache
def bracket(u, v):
    return br(basisw(u[0])[u[1]], basisw(v[0])[v[1]])


@cache
def group(g):
    m, p = matrix([bracket(*z) for z in g]).rref()
    return [[(g[i], c) for i, c in enumerate(m.row(k)) if c] for k in range(len(p))]


def eqs(C):
    x = {v: i for i, v in enumerate(C)}
    tab = defaultdict(list)
    for u, v in combinations_with_replacement(C, 2):
        if bracket(u, v):
            tab[tuple(a + b for a, b in zip(u[0], v[0]))].append((u, v))
    D = []
    for l in tab.values():
        for row in group(tuple(l)):
            D.append(
                "+".join(f"({c if u==v else 2*c})*x{x[u]}*x{x[v]}" for (u, v), c in row)
            )
    return D


def greedy(C):
    for i, j, k, l in combinations(range(len(C)), 4):
        u, v, w, z = [C[m][0] for m in (i, j, k, l)]
        d = axis(u, v, w)
        if not dot(z, d):
            continue
        zeros = (
            list(range(i))
            + [r for r in range(i + 1, j) if C[r][0] != u]
            + [r for r in range(j + 1, k) if any(axis(u, v, C[r][0]))]
            + [r for r in range(k + 1, l) if dot(d, C[r][0])]
        )
        yield (i, j, k, l), zeros


def examine(rows, count, dim):
    jobs = []
    head = (
        "ring r=0,("
        + ",".join("x" + str(i) for i in range(dim))
        + "),dp;\noption(redSB);\nideal I,J;\n"
    )
    prog = [head]
    for m, (h, z, L, cs, n) in enumerate(rows):
        if cs[0] != count:
            continue
        assert n <= dim
        C = cols(L)
        poly = eqs(C)
        prog.append(
            "I=" + ",".join(poly + [f"x{i}" for i in range(n, dim)] or ["0"]) + ";\n"
        )
        for pt, zeros in greedy(C):
            sets = [f"x{i}-1" for i in pt] + [f"x{i}" for i in zeros]
            prog.append(
                f'J=slimgb(I+ideal({",".join(sets)}));if(reduce(1,J)!=0){{print("@{len(jobs)}:"+string(dim(J)));}}\n'
            )
            jobs.append((m, pt))
    prog.append('print("DONE");\n')
    text = subprocess.run(
        ["Singular", "-q"],
        input="".join(prog),
        text=True,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    ).stdout
    assert (
        text.strip().endswith("DONE")
        and "?" not in text
        and "error" not in text.lower()
    )
    keep = {}
    for line in text.splitlines():
        if line.startswith("//") or not line or line == "DONE":
            continue
        assert line.startswith("@"), line
        j, dimq = map(int, line[1:].split(":"))
        m, p = jobs[j]
        assert dimq >= 0
        keep.setdefault(m, []).append([list(p), dimq])
    hist = Counter(v for l in keep.values() for _, v in l)
    return dict(
        roots=count,
        gradings=sum(t[3][0] == count for t in rows),
        pivots=len(jobs),
        dimensions=dict(sorted(hist.items())),
        nonempty=[
            dict(h=rows[m][0], degree=rows[m][1], pivots_and_dimensions=l)
            for m, l in sorted(keep.items())
        ],
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(candidates())
    assert len(rows) == 2370
    answers = []
    # Four roots force the principal grading, realized by A wedge B in the text.
    assert [(h, z) for h, z, L, cs, n in rows if cs[0] == 4] == [((0, 1, 2, 3, 4), 1)]
    for count in (3, 2, 1, 0):
        d = examine(rows, count, [12, 18, 23, 27, 32][count])
        print(
            count,
            d["gradings"],
            d["pivots"],
            len(d["nonempty"]),
            d["dimensions"],
            flush=True,
        )
        assert len(d["nonempty"]) == (36, 20, 7, 4)[count]
        assert max(d["dimensions"]) == (5, 2, 1, 1)[count]
        answers.append(d)
    text = json.dumps(answers[::-1], indent=2) + "\n"
    if args.write:
        TARGET.write_text(text)
    else:
        assert TARGET.read_text() == text
