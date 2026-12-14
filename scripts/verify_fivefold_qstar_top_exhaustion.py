#!/usr/bin/env python3
"""Exhaust the 18-dimensional components at q_* on the fivefold.

Rebuild the 137 equations, check the two extreme projections and affine
charts over Q, then bound multiplicities in all 126 directions.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
import subprocess
import tempfile
from pathlib import Path

import flint
import numpy as np
import verify_fivefold_qstar_extremes as E
from verify_fivefold_qstar_extremes import Q, mm, matrix, arr

CERTIFICATE = E.CERTIFICATE.with_name("fivefold_qstar_top_exhaustion.json")
F = flint.fmpq
names = "x1 x2 x4 x11 x12 x15 x16 x21 x13 x0 x3 x9 y4 y5 y1 y6 y0 y2 y3".split()
R = flint.fmpq_mpoly_ctx.get(names)
X = R.gens()
b, c, l, h, k, u, v, r, s, a, d, e, p, q, g, j, y, w, z = X
zero = R.constant(0)
one = R.constant(1)


def restricted(model):
    keep = [n for i, n in enumerate(Q.NAMES) if abs(E.S.W[i]) <= (1 if i < 22 else 2)]
    assert sorted(keep) == sorted(names)
    args = [X[names.index(n)] if n in names else zero for n in Q.NAMES]
    all_eq = [f for block in model["equations"].values() for f in block]
    assert len(all_eq) == 137
    G = [t for f in all_eq if (t := f.compose(*args))]
    assert len(G) == 117
    return G


# Each graph gives the dependent coordinates in terms of the free ones.
# Indices refer to names, not the Euler basis.
P = 2 * k * k - 5 * k * v + 2 * v * v
plus = [
    {12: P, 2: -v, 1: -k + v},
    {12: P, 2: 3 * k - 3 * v, 1: -4 * k + 3 * v},
    {12: -F(40, 49) * v * v, 4: F(6, 7) * v, 2: -F(3, 7) * v},
    {12: P, 2: -4 * k + 3 * v, 1: 11 * k - 11 * v},
    {12: zero, 4: 2 * v, 1: -2 * l + v},
    {12: zero, 4: F(1, 2) * v, 2: -F(3, 2) * v, 1: -F(1, 4) * v},
    {12: zero, 4: 2 * v, 2: -v},
]
minus = [
    {13: zero, 7: zero, 0: -2 * h - u},
    {13: zero, 7: zero, 3: u},
    {13: F(1, 18) * r * r, 5: F(2, 3) * r, 3: r, 0: F(1, 6) * r},
    {13: -u * r + r * r, 3: 5 * u - 4 * r, 0: -11 * u + 11 * r},
    {13: 3 * u * r - 3 * r * r, 3: u, 0: u - r},
    {13: F(1, 8) * r * r, 5: F(7, 8) * r, 3: F(3, 8) * r},
    {13: 7 * u * r - 6 * r * r, 3: -3 * u + 3 * r, 0: 5 * u - 4 * r},
]


def polys(G):
    return ",\n".join(map(str, G))


def ring(indices):
    vars = ",".join(names[t] for t in indices)
    weights = ",".join("1" if t < 12 else "2" for t in indices)
    return f"ring A=0,({vars}),wp({weights});\n"


def graphs(G, sign, indices, charts):
    assert {names[i] for i in indices} == {
        n for i, n in enumerate(Q.NAMES) if E.S.W[i] == sign * (1 if i < 22 else 2)
    }
    sub = [x if i in indices else zero for i, x in enumerate(X)]
    B = [t for f in G if (t := f.compose(*sub))]
    script = ring(indices) + "ideal I=" + polys(B) + ";ideal J=std(I);\n"
    for m, chart in enumerate(charts, 1):
        assert set(chart) <= set(indices)
        assert all(
            not any(exp[i] for i in chart)
            for f in chart.values()
            for exp in f.to_dict()
        )
        script += f"ideal C{m}=" + polys(X[i] - f for i, f in chart.items()) + ";\n"
    script += """
ideal K=std(intersect(C1,C2,C3,C4,C5,C6,C7));
print("graphs "+string(size(K))+" "+string(size(reduce(I,K))));
int ii;
for(ii=1;ii<=size(K);ii++){if(reduce(K[ii]^3,J)!=0){print("FAIL cube");}}
kill ii;
kill A;
"""
    return script


def cell(G, indices, label):
    return ring(indices) + "ideal I=" + polys(G) + f""";
ideal J=std(I);
print("cell {label} "+string(dim(J)));
kill A;
"""


def subst(G, args):
    return [t for f in G if (t := f.compose(*args))]


def outer(G):
    # Set the first nonzero linear form to one using the degree action.
    script = ""
    labels = []
    for i, H in enumerate(plus, 1):
        for t, L in enumerate(minus, 1):
            graph = H | L
            args = [graph.get(idx, x) for idx, x in enumerate(X)]
            free = [idx for idx in range(len(X)) if idx not in graph]
            B = subst(G, args)
            for m, f in enumerate((k - 2 * v, l + v, h - u, r), 1):
                linear = f.compose(*args)
                if not linear:
                    continue
                terms = linear.to_dict()
                assert all(sum(ex) == 1 for ex in terms)
                idx = min(ex.index(1) for ex in terms)
                coeff = next(q0 for ex, q0 in terms.items() if ex[idx])
                free.remove(idx)
                rep = list(X)
                rep[idx] = X[idx] + (one - linear) / coeff
                assert linear.compose(*rep) == one
                label = f"{i}{t}{m}"
                labels.append(label)
                script += cell(subst(B, rep), free, label)
                rep[idx] = X[idx] - linear / coeff
                args = [x.compose(*rep) for x in args]
                B = subst(B, rep)
            assert all(not f.compose(*args) for f in (k - 2 * v, l + v, h - u, r, p, q))
    assert len(labels) == 112
    return script, labels


def inner(G):
    graph = plus[6] | minus[1]
    args = [graph.get(idx, x) for idx, x in enumerate(X)]
    free = [idx for idx in range(len(X)) if idx not in graph]
    B = subst(G, args)
    script = ""
    for idx in [8, 14, 15, 18]:
        free.remove(idx)
        rep = list(X)
        rep[idx] = one
        script += cell(subst(B, rep), free, names[idx])
        rep[idx] = zero
        B = subst(B, rep)
    assert free == [0, 1, 5, 6, 9, 10, 11, 16, 17]
    N = y + d * e
    assert F(1, 4) * (2 * a + e) * (N - 6 * w) in B
    assert u * (N - w) - b * w in B
    return script


def check_charts(G):
    script = "option(redSB);\n"
    script += graphs(G, 1, [1, 2, 4, 6, 12], plus)
    script += graphs(G, -1, [0, 3, 5, 7, 13], minus)
    body, labels = outer(G)
    script += body + inner(G) + 'print("END");quit;\n'
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "charts.sing"
        path.write_text(script)
        run = subprocess.run(
            ["Singular", "-q", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
    lines = [
        line.strip()
        for line in run.stdout.splitlines()
        if line.strip() and not line.startswith("//")
    ]
    assert lines[:2] == ["graphs 10 0", "graphs 9 0"] and lines[-1] == "END", lines[:10]
    assert len(lines) == 2 + len(labels) + 4 + 1, lines[-12:]
    dims = {}
    for label, line in zip(labels + ["x13", "y1", "y6", "y3"], lines[2:-1]):
        token, name, dim = line.split()
        assert token == "cell" and name == label
        dims[label] = int(dim)
    assert Counter(dims[t] for t in labels) == {0: 21, 1: 55, 2: 31, 3: 5}
    assert [dims[i] for i in ["x13", "y1", "y6", "y3"]] == [2, -1, -1, 1]
    return dims


def omega_point(model, J, params, hilbert):
    a0, b0, c0, d0, e0, u0, v0 = params
    base = [0] * 29
    for idx, val in zip(
        [0, 1, 2, 3, 9, 15, 16, 4, 11, 12, 22], params + [-v0, u0, 2 * v0, -d0 * e0]
    ):
        base[idx] = val
    assert all(not f(*base) for block in model["equations"].values() for f in block)
    f = np.zeros(126, np.float32)
    f[125], f[103] = 1, -1
    for i, pol in model["coefficients"].items():
        val = pol(*base)
        assert val.q == 1
        f[i] += int(val)
    f %= 31
    A = mm(J, f)
    assert not mm(A, f).any()
    ker, k0 = matrix(A).nullspace()
    trial = E.trial(J, arr(ker)[:, :k0], A, 17, 7, target=1)
    assert trial["hilbert"] == hilbert
    return dict(
        omega=params,
        euler_mod31={str(i): int(f[i]) for i in np.flatnonzero(f)},
        cut=trial,
    )


def compute():
    _, model = Q.reconstruct()
    charts = check_charts(restricted(model))
    full = E.raw(model)
    J = full[E.submat(full)].astype(np.float32)
    assert J.shape == (450, 126, 126)
    return dict(
        charts=charts,
        prime=31,
        full_sha256=sha256(full.tobytes()).hexdigest(),
        points=[
            omega_point(model, J, params, hs)
            for params, hs in [
                ([0, 5, 0, 0, 0, 1, 0], [1, 8, 24, 21, 22, 1]),
                ([0, 0, -5, 0, 0, 0, 1], [1, 8, 24, 20, 23, 4, 2, 1]),
                ([1, 0, 0, 2, 3, 0, 0], [1, 4, 6, 1]),
            ]
        ],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if options.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: 112 outer and four inner charts over Q, three full 17-cuts mod 31")
