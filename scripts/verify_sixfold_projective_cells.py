#!/usr/bin/env python3
"""Disjoint rational parameter sets for projective gradings with at most three roots."""

import json, subprocess
from verify_sixfold_projective_short import TARGET, W, cols, eqs, dot, greedy


def cases():
    # Rebuild the rational Jacobi equations on each of the 334 charts.
    u = 0
    for group in json.loads(TARGET.read_text()):
        for case in group["nonempty"]:
            h, d = case["h"], case["degree"]
            C = cols([w for w in W if dot(w, h) == d])
            Z = dict(greedy(C))
            P = eqs(C)
            for pivot, dim in case["pivots_and_dimensions"]:
                I = (
                    P
                    + ["x%d-1" % i for i in pivot]
                    + ["x%d" % i for i in Z[tuple(pivot)]]
                )
                yield u, C, I, pivot, h, d, dim
                u += 1


def raw():
    # Candidate components are checked by both inclusions up to radical.
    # Each generator of their intersection has 16th power in I.
    prog = ['LIB "primdec.lib";']
    for u, C, I, pivot, h, d, dim in cases():
        if not u:
            n = 0
        if len(C) != n:
            if n:
                prog.append("kill r;")
            n = len(C)
            prog += [
                "ring r=0,(" + ",".join("x%d" % i for i in range(n)) + "),dp;",
                "ideal I,J,U,B;list L;int k,l,m;poly a;option(redSB);",
            ]
        prog += [
            "I=" + ",".join(I) + ";",
            f'print("@{u}");L=minAssGTZ(I);B=slimgb(I);U=ideal(1);for(k=1;k<=size(L);k++){{J=std(L[k]);if(size(reduce(I,J))){{print("FAIL");}}U=intersect(U,J);print("="+string(dim(J))+":"+string(J));}}U=std(U);for(l=1;l<=size(U);l++){{a=reduce(U[l],B);for(m=0;m<4;m++){{a=reduce(a*a,B);}}if(a!=0){{print("FAILED");}}}}',
        ]
    prog.append('print("DONE");')
    return "\n".join(prog)


from collections import defaultdict, Counter
import sympy as S

X = S.symbols("x0:32")
symbols = dict(zip(map(str, X), X))


def parse(raw):
    ps = defaultdict(list)
    for row in raw.splitlines():
        if row.startswith("@"):
            u = int(row[1:])
        elif row.startswith("="):
            d, l = row[1:].split(":")
            ps[u].append((int(d), tuple(sorted(l.split(",")))))
        else:
            assert row.startswith("//") or row == "DONE" or not row, row
    return {u: sorted(ps[u], key=lambda x: (-x[0], x[1])) for u in ps}


def solve(P, n):
    q = [unpack(a) for a in P]
    rows = {}
    variables = set(X[:n])
    while True:
        for i, f in enumerate(q):
            for v in sorted(f.free_symbols, key=str):
                c = f.diff(v)
                if c.is_number and c:
                    break
            else:
                continue
            u = S.expand(v - f / c)
            rows[v] = u
            variables.remove(v)
            q = [S.expand(g.xreplace({v: u})) for g in q if g != f]
            q = [g for g in q if g]
            break
        else:
            break
    return sorted(variables, key=str), rows, q


from argparse import ArgumentParser

DEST = TARGET.with_name("sixfold_projective_cells.json")


def unpack(a):
    assert all(c in "x0123456789+-*/^() " for c in a)
    return S.sympify(a.replace("^", "**"), locals=symbols)


def normalized_graph(P, n, d):
    Z, rows, q = solve(P, n)
    denominators = []
    special = False
    if Z == [X[11], X[12], X[2]] and d == 2:
        # Change the remaining variable x11 to x11+x12.
        assert q == [X[11] * X[2] + X[12] * X[2] - X[12] + 1]
        rows[X[12]] = 1 + X[11] * X[2]
        rows[X[11]] = X[11] - rows[X[12]]
        Z.remove(X[12])
        special = True
        q = []
    while q:
        for g in q:
            for x in sorted(g.free_symbols, key=str):
                a = g.diff(x)
                if x in a.free_symbols:
                    continue
                b = S.expand(g - a * x)
                if (
                    len(a.free_symbols | b.free_symbols) > 1
                    or not S.gcd(a, b).is_number
                ):
                    continue
                break
            else:
                continue
            break
        else:
            raise AssertionError((Z, q))
        # Coprimality in one variable makes a invertible on the solution set.
        denominators.append(a)
        rows[x] = S.cancel(-b / a)
        Z.remove(x)
        q = [S.cancel(f.xreplace({x: rows[x]})).as_numer_denom()[0] for f in q]
        q = [f for f in q if f]
    assert len(Z) == d
    expressions = {v: v for v in Z}
    for x, z in reversed(list(rows.items())):
        expressions[x] = (
            z if special and x in (X[11], X[12]) else S.cancel(z.xreplace(expressions))
        )
    if special:
        assert S.expand(expressions[X[11]] + expressions[X[12]] - X[11]) == 0
    assert all(S.cancel(unpack(g).xreplace(expressions)) == 0 for g in P)
    return (
        Z,
        expressions,
        [S.cancel(a.xreplace(expressions)).as_numer_denom()[0] for a in denominators],
        special,
    )


def bad_values(f):
    assert f != 0
    bad = set()
    for p, e in S.factor_list(f)[1]:
        assert len(p.free_symbols) == 1, p
        v = next(iter(p.free_symbols))
        a = p.diff(v)
        assert a.is_number and a, p
        bad.add((v, S.cancel(v - p / a)))
    return bad


def families(n, primes):
    # Remove earlier graphs using the gcd of their pulled-back equations.
    prev = []
    for d, P in primes:
        Z, F, nonzero, sp = normalized_graph(P, n, d)
        bad = set()
        for a in nonzero:
            bad.update(bad_values(a))
        for earlier in prev:
            generators = [
                S.cancel(unpack(f).xreplace(F)).as_numer_denom()[0] for f in earlier
            ]
            g = S.gcd_list(generators)
            assert g != 0
            if len(Z) > 1:
                assert S.groebner(
                    [S.cancel(f / g) for f in generators], *Z, domain=S.QQ
                ).contains(S.Integer(1))
            bad.update(bad_values(g))
        prev.append(P)
        yield dict(
            parameters=[str(x) if not sp or x != X[11] else "x11+x12" for x in Z],
            exclude={
                str(v): [
                    str(a)
                    for x, a in sorted(bad, key=lambda t: (str(t[0]), t[1]))
                    if x == v
                ]
                for v in Z
            },
            image=[str(F[x]) for x in X[:n]],
        )


def table(ps, cases):
    data = []
    counts = Counter()
    for u, C, I, pivot, h, d, dim in cases:
        n = len(C)
        m = S.Matrix([list(C[k][0][:4]) for k in pivot])
        index = abs(int(m.det()))
        assert index % d == 0
        points = list(families(n, ps[u]))
        if index > d:
            assert index == 2 * d and h == [0, 1, 2, 3, 4] and d == 5
            for a in points:
                assert all(
                    v == "0" or all(t.q == 1 for t in S.Matrix([C[j][0][:4]]) * m.inv())
                    for j, v in enumerate(a["image"])
                )
        assert max(len(a["parameters"]) for a in points) == dim
        for a in points:
            counts[tuple(sorted(len(e) for e in a["exclude"].values()))] += 1
        data.append(dict(h=h, d=d, pivot=pivot, index=index, classes=points))
    assert counts == {
        (): 275,
        (0,): 134,
        (1,): 27,
        (2,): 6,
        (3,): 1,
        (0, 0): 29,
        (1, 1): 1,
        (0, 1): 1,
        (0, 0, 0): 10,
        (0, 0, 0, 0): 4,
        (0, 0, 0, 0, 0): 1,
    }
    assert sum(k["index"] > k["d"] for k in data) == 4
    print(counts, sum(counts.values()))
    assert len(data) == len(ps) == 334
    return data


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    out = subprocess.run(
        ["Singular", "-q"],
        input=raw(),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=True,
    ).stdout
    assert out.strip().endswith("DONE") and "?" not in out
    result = table(parse(out), cases())
    text = json.dumps(result, indent=2) + "\n"
    if args.write:
        DEST.write_text(text)
    else:
        assert DEST.read_text() == text
