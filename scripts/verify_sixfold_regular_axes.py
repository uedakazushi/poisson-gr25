#!/usr/bin/env python3
"""The eleven regular one-dimensional tori on Gr(2,5), over QQ."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import subprocess
import sympy as S

import polyvectors as P
import verify_sixfold_torus_weights as flats
from verify_sixfold_t2_pair import basis, field, tor, root, matrix, br

DEST = Path(__file__).resolve().parents[1] / "certificates" / "sixfold_regular_axes.json"
ZERO = (0,) * 5
X = S.symbols("x:32")


def neg(w):
    return tuple(-i for i in w)


def basis_data(n):
    data = flats.lines[n - 1]
    columns = tor + root
    wt = [ZERO] * 12
    for a in data["weights"]:
        for b in (a, neg(a)):
            for pair in basis(b):
                columns.append(field(pair))
                wt.append(b)
    assert len(columns) == data["dimension"]
    assert matrix([P.sparse_column(q) for q in columns]).rank() == len(columns)
    return columns, wt


def jacobi(columns, wt):
    groups = defaultdict(list)
    for i, j in combinations_with_replacement(range(len(columns)), 2):
        row = br(columns[i], columns[j])
        if row:
            w = tuple(a + b for a, b in zip(wt[i], wt[j]))
            groups[w].append((i, j, row))
    eqs = []
    for entries in groups.values():
        m, piv = matrix([r for i, j, r in entries]).rref()
        for k in range(len(piv)):
            terms = []
            for (i, j, _), c in zip(entries, m.row(k)):
                if c:
                    terms.append(f"({c if i == j else 2*c})*x{i}*x{j}")
            eqs.append("+".join(terms))
    return eqs


def pivots(wt):
    for i, j, k in combinations(range(12, len(wt)), 3):
        if not any(flats.axis(wt[i], wt[j], wt[k])):
            continue
        zeros = [u for u in range(12, i)]
        zeros += [u for u in range(i + 1, j) if wt[u] not in (wt[i], neg(wt[i]))]
        zeros += [u for u in range(j + 1, k) if any(flats.axis(wt[i], wt[j], wt[u]))]
        yield (i, j, k), zeros


# The output of minAssGTZ is only a proposal.  We check both containments
# on reduced sets and the form of every proposed graph independently.
CHECK = """
proc check_chart(ideal equations, string t)
{
    ideal g=std(equations);
    if (dim(g)<0) {if (reduce(1,g)!=0) {ERROR("empty");} return();}
    int j,k; string live="";
    for(j=13;j<=nvars(basering);j++)
    {
        if (reduce(var(j)^16,g)!=0) {live=live+","+string(j-1);}
    }
    print("@"+t+live);
    ideal u=std(equations+Z);
    if (dim(u)<0) {if(reduce(1,u)!=0) {ERROR("empty null");} return();}
    list L=minAssGTZ(u);
    ideal h; ideal common=1;
    if (size(L)==0) {ERROR("no proposal");}
    for(j=1;j<=size(L);j++)
    {
        h=std(L[j]);
        if(size(reduce(u,h))!=0) {ERROR("invalid proposal");}
        print("="+string(h));
        common=intersect(common,h);
    }
    common=std(common);
    poly p;
    for(j=1;j<=size(common);j++)
    {
        p=reduce(common[j],u);
        for(k=1;k<=4 && p!=0;k++) {p=reduce(p^2,u);}
        if (p!=0) {ERROR("not a cover");}
    }
}
"""


def singular(wt, eqs):
    variables = list(map(str, X[:len(wt)]))
    program = [
        'LIB "primdec.lib";',
        "ring r=0,(" + ",".join(variables) + "),dp;",
        "option(redSB); option(redTail);",
        "ideal I=" + ",\n".join(eqs) + ";",
        "ideal Z=" + ",".join(variables[:12]) + ";",
        CHECK,
    ]
    keys = {}
    for t, zeros in pivots(wt):
        name = "_".join(map(str, t))
        keys[name] = t
        a = [f"x{i}" for i in zeros] + [f"x{i}-1" for i in t]
        program.append('check_chart(I+ideal(' + ",".join(a) + '),"' + name + '");')
    program.append('print("AXES DONE");')
    proc = subprocess.run(["Singular", "-q"], input="\n".join(program) + "\n",
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    lines = proc.stdout.splitlines()
    assert lines[-1] == "AXES DONE" and not any(
        "?" in l or "error" in l.lower() for l in lines
    ), proc.stdout[-2500:]
    rows = {}
    for line in lines:
        if line.startswith("@"):
            name, *active = line[1:].split(",")
            assert name in keys and name not in rows
            rows[name] = (list(map(int, active)), [])
        if line.startswith("="):
            rows[name][1].append(line[1:])
    return len(keys), rows


@cache
def positive(weights):
    # Last two entries of the cocharacter can be zero since the axis is regular.
    for triple in combinations(weights, 3):
        A = S.Matrix([w[:3] for w in triple])
        if A.det() == 0:
            continue
        v = A.inv() * S.ones(3, 1)
        z = tuple(int(x * S.ilcm(*(y.q for y in v))) for x in v) + (0, 0)
        if all(sum(a*b for a, b in zip(w, z)) > 0 for w in weights):
            return z
    raise AssertionError(weights)


def graph(eqs, size):
    # Solve linear equations.  The only remainders are a bilinear graph
    # over A^2 or an affine translate of a nonzero hyperbola.
    env = {str(x): x for x in X}
    expressions = [S.sympify(r.replace("^", "**"), locals=env) for r in eqs.split(",")]
    m, piv = S.linear_eq_to_matrix(
        [e for e in expressions if S.Poly(e).total_degree() == 1], X[:size]
    )
    R, piv = m.row_join(piv).rref()
    assert size not in piv
    free = [x for i, x in enumerate(X[:size]) if i not in piv]
    sol = {X[i]: R[k, size] - sum(R[k, j]*X[j] for j in range(size) if j not in piv)
           for k, i in enumerate(piv)}
    extra = {p for e in expressions if (p := e.xreplace(sol).expand()) != 0}
    shape = f"A{len(free)}"
    if extra:
        (p,) = extra
        if len(free) == 3:
            x = next(z for z in free if p.diff(z).is_number and p.diff(z) != 0)
            sol[x] = (x - p/p.diff(x)).expand()
            shape = "A2"
        else:
            x, y = free
            f = S.Poly(p, x, y)
            a, b, c, d = [f.coeff_monomial(m) for m in (x*y, x, y, 1)]
            assert a != 0 and a*d != b*c and (p-a*x*y-b*x-c*y-d).expand() == 0
            sol[y] = -(b*x+d)/(a*x+c)
            shape = "Gm"
    assert shape in ("A0", "A1", "A2", "Gm")
    active = [i for i in range(size) if X[i] not in sol or sol[X[i]] != 0]
    assert all(i >= 12 for i in active)
    return shape, active


@cache
def action(root_index, pair):
    return P.sparse_column(P.lie_derivative(P.vectors[root_index], field(pair)))


def deformation(axis, wt, pairs, active):
    h = [{} for _ in range(6)]
    for j, a in enumerate(axis):
        h = [P.add(p, q, a) for p, q in zip(h, P.vf(j, j))]
    for r, (i, j) in enumerate(P.labels[:20]):
        if any(action(r, pairs[k]) for k in active):
            continue
        # Project the entire infinitesimal orbit to the T-root e_i-e_j.
        span = []
        for v, (a, b) in enumerate(P.labels[:20]):
            req = tuple(int(l == i)-int(l == j)-int(l == a)+int(l == b)
                        for l in range(5))
            span += [action(v, pairs[k]) for k in active if wt[k] == req]
        candidate = P.sparse_column(P.wedge(h, P.vectors[r]))
        rank = matrix(span).rank()
        if matrix(span + [candidate]).rank() == rank + 1:
            return {"unit": [i, j], "projected_bound": rank}
    raise AssertionError((axis, active))


def axis_record(n):
    cols, wt = basis_data(n)
    a = flats.lines[n-1]["axis"]
    pairs = [None]*12 + [p for w in flats.lines[n-1]["weights"]
                          for v in (w, neg(w)) for p in basis(v)]
    eqs = jacobi(cols, wt)
    count, solutions = singular(wt, eqs)
    charts = {}
    totals = Counter()
    for name, (live, candidates) in sorted(solutions.items()):
        v = positive(tuple(sorted({wt[j] for j in live})))
        pieces = []
        for g in sorted(candidates):
            shape, active = graph(g, len(cols))
            assert set(active) <= set(live)
            totals[shape] += 1
            pieces.append({"shape": shape, "ideal": g, **deformation(a, wt, pairs, active)})
        charts[name] = {"possible": live, "positive": v, "null": pieces}
    print(n, count, len(solutions), sum(bool(r["null"]) for r in charts.values()),
          dict(totals), flush=True)
    return {"axis": a, "weights": wt, "count": count, "charts": charts}


def maximal():
    data = json.loads(DEST.with_name("sixfold_cyclic_all.json").read_text())
    output = defaultdict(list)
    for row in data["classes"]:
        if not row["maximal"] or row["rank"] != 3:
            continue
        weights = [data["rays"][i][1] for i in row["indices"]]
        a = next(a for t in combinations(weights, 3) if any(a := flats.axis(*t)))
        assert all(sum(b*c for b, c in zip(a, w)) == 0 for w in weights)
        if len(set(a)) == 5:
            assert not row["forced_zero"]
            n = next(j for j, r in enumerate(flats.lines, 1) if r["axis"] == flats.canon(a))
            output[n].append(row["indices"])
    assert {k: len(v) for k, v in output.items()} == {13: 4, 20: 3}
    return output


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    cert = dict(components=maximal(), axes={n: axis_record(n) for n in range(13, 24)})
    result = json.dumps(cert, indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified regular axes, null charts and transverse deformations.")
