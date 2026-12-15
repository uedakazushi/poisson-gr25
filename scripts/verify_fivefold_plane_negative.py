#!/usr/bin/env python3
"""Finite normal slices on three regular planes via weighted Jacobi elimination."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
import json
import subprocess

import sympy as S

from verify_fivefold_plane_regular import CERTIFICATE, graphs, section
from verify_fivefold_projective_planes import W, dot
from verify_fivefold_shear_exclusions import E, F, L, V, bracket, col, orbit, span

DEST = CERTIFICATE.with_name("fivefold_plane_negative.json")
# plane equation, unit of weight, cutoff, colength bound
DATA = {
    (6, 1): ((5, 1, -3, 10), 2, 9, 47),
    (9, 5): ((2, 1, -3, 5), 1, 6, 27),
    (17, 3): ((3, 1, -5, 8), 2, 5, 73),
}


@lru_cache(None)
def pair(i, j):
    return bracket(E[i], E[j])


def jacobian(c):
    columns = []
    for j in range(126):
        row = {}
        for i, v in c.items():
            L.accumulate(row, pair(*sorted([i, j])), v)
        columns.append(row)
    return span(columns)


def weighted_equations(D, basis, degrees, limit, shifts, unit):
    # A monomial is stored as a sorted tuple of variable indices.
    variables = S.symbols(f"z:{len(basis)}")

    def monomial(m):
        return S.prod(variables[i] for i in m)

    equations, counts = [], []
    occupied = set()
    terms = {(i,): V.combine(a, E) for i, a in enumerate(basis)}
    for weight in range(2, limit + 1):
        rhs = defaultdict(dict)
        for i, j in combinations_with_replacement(terms, 2):
            m = tuple(sorted(i + j))
            if sum(degrees[t] for t in m) != weight:
                continue
            a = F(-1, 2) if i == j else F(-1)
            L.accumulate(rhs[m], bracket(terms[i], terms[j]), a)

        # Project onto the selected Jacobian columns. Each remaining row
        # is an equation. Compress this row space via column relations.
        rest = L.Span()
        rows = set()
        keys = list(rhs)
        for idx, m in enumerate(keys):
            obstruction, lift = D.solve(rhs[m])
            assert all(shifts[j] == weight * unit for j in lift)
            rows.update(obstruction)
            rest.add(obstruction, idx)
            if lift:
                terms[m] = V.combine(lift, E)
        assert occupied.isdisjoint(rows)
        occupied.update(rows)
        counts.append(len(rest))
        for i in rest.selected:
            f = monomial(keys[i])
            for rel in rest.relations:
                if i in rel:
                    assert rel[max(rel)] == 1
                    f -= S.Rational(str(rel[i])) * monomial(keys[max(rel)])
            g = S.Poly(f, *variables, domain=S.QQ).clear_denoms()[1]
            equations.append(str(g.as_expr()).replace("**", "^"))
    return variables, equations, counts


def finite(variables, degrees, equations, bound, cutoff):
    names = ",".join(map(str, variables))
    weights = ",".join(map(str, degrees))
    code = (
        f"ring r=0,({names}),wp({weights});\n"
        f"ideal I=std(ideal({','.join(equations)}));\n"
        'ideal H=kbase(I); int j; int k=0;\n'
        'for(j=1;j<=size(H);j++){if(deg(H[j])>k){k=deg(H[j]);}}\n'
        f'if(k<={cutoff} && dim(I)==0 && vdim(I)=={bound}){{print("DONE");}}\nquit;\n'
    )
    p = subprocess.run(
        ["Singular", "-q"], input=code, capture_output=True, text=True, check=True
    )
    log = p.stdout + p.stderr
    assert "DONE" in log and "?" not in log, log[:900]


def verify(key, h):
    plane, unit, cutoff, bound = DATA[key]
    shifts = [plane[3] - dot(plane[:3], w) for w in W]
    assert all(shifts[i] == 0 for i in h)
    params = sorted(set().union(*(v.free_symbols for v in h.values())), key=str)
    vals = dict.fromkeys(params, S.Integer(2))

    def at(row):
        return {i: F(str(v.subs(vals))) for i, v in row.items() if v.subs(vals)}

    c = at(h)
    assert set(c) == set(h)
    q = V.combine(c, E)
    assert not bracket(q, q)
    tangent = orbit(q)
    assert len(span(tangent)) == 14
    for x in params:
        tangent.append(col(V.combine(at({i: v.diff(x) for i, v in h.items()}), E)))
    T = span(tangent)
    dim = len(T)
    assert dim == 14 + len(params)
    D = jacobian(c)
    basis, degrees = [], []
    for a in D.relations:
        if T.add(col(V.combine(a, E)), 100 + len(basis))[0]:
            assert len({shifts[i] for i in a}) == 1
            deg, rem = divmod(shifts[max(a)], unit)
            assert deg > 0 and rem == 0
            degrees.append(deg)
            basis.append(a)
    assert len(T) == 126 - len(D)
    variables, eqs, counts = weighted_equations(D, basis, degrees, cutoff, shifts, unit)
    finite(variables, degrees, eqs, bound, max(6, cutoff))
    return dict(
        key=list(key),
        point={str(i): str(v) for i, v in c.items()},
        dim=dim,
        tangent=len(T),
        free_columns=[max(a) for a in basis],
        degrees=degrees,
        equations_by_weight_from_two=counts,
        length_bound=bound,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = [verify(k, section(p)) for k, p, _ in graphs() if k in DATA]
    assert len(result) == 3
    if args.write:
        DEST.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(DEST.read_text()) == result
    print("PASS: three finite weighted normal slices on regular planes.")
