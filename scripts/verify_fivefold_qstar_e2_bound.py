#!/usr/bin/env python3
"""Exact two-chart bounds for the positive E2 fibre at q*.

Rebuild the positive equations. In Singular over Q, check containment in
the union of seven explicit sets per chart by normal forms of powers of
generators of the intersection. No primary decomposition is used.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import subprocess
import tempfile

import flint
from verify_fivefold_qstar_omega18 import P, Q, V, pfaffian
from verify_fivefold_qstar_rank_one import restore

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_e2_bound.json")
CTX = flint.fmpq_mpoly_ctx.get(Q.NAMES)
X = list(CTX.gens())
ZERO = CTX.constant(0)


def low(tensor, order):
    return [{k: p for k, p in row.items() if sum(k) <= order} for row in tensor]


def pf_coefficients(q, order):
    return [
        p
        for j in (3, 4)
        for k, p in sorted(pfaffian(low(q, order), 0, 1, 2, j).items())
        if sum(k) == order
    ]


def remove_linear(z, equations, indices):
    # Solve for prescribed coordinates only if the pivot is a constant unit.
    for i in indices:
        p = min(
            (p for p in equations if p.derivative(i) and p.derivative(i).is_constant()),
            key=len,
        )
        z[i] = X[i] - p / p.derivative(i).leading_coefficient()
        equations = [p.compose(*z) for p in equations]
    return equations


def vertical_minors(q):
    _, _, _, lie = Q.C.C.chart_model()
    cols = [
        P.sparse_column(P.lie_derivative(lie[j], low(q, 2))) for j in (8, 9, 14, 10, 11)
    ]
    rows = [
        [c.get(h, ZERO) for c in cols]
        for h in sorted(set().union(*cols), key=lambda k: (sum(k[1]), k))
        if sum(h[1]) <= 1
    ]
    for _ in range(3):
        i, j = next(
            (i, j)
            for i, row in enumerate(rows)
            for j, p in enumerate(row)
            if p and p.is_constant()
        )
        pivot = rows.pop(i)
        c = pivot.pop(j).leading_coefficient()
        rows = [
            [
                p - row[j] * f / c
                for p, f in zip(row[:j] + row[j + 1 :], pivot, strict=True)
            ]
            for row in rows
        ]
    assert all(len(row) == 2 for row in rows)
    return [a * d - b * c for (a, b), (c, d) in combinations(rows, 2)]


def constraints():
    source, m = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    q = V.combine(restore(m, X), m["E"])
    z = X.copy()
    assert not any(remove_linear(z, pf_coefficients(q, 1), (4, 8, 11, 12, 13, 14, 21)))
    z[7] = z[18] = ZERO
    quad = [p.compose(*z) for p in pf_coefficients(q, 2)]
    quad = remove_linear(z, quad, (23, 25, 26, 27, 28))
    q = V.combine(restore(m, z), m["E"])
    pos = [p.compose(*z) for w in range(2, 6) for p in m["equations"][w]]
    assert len(pos) == 137
    eqs = pos + quad + pf_coefficients(q, 3) + vertical_minors(q)
    return z, [p for p in eqs if p]


def candidates(side):
    a, u, v, b, h, c, d, k, e, r, s, t, y, w = [
        X[i] for i in (0, 1, 2, 3, 5, 6, 9, 10, 15, 16, 19, 20, 22, 24)
    ]
    common = [c, k, b - d, w, y + d * d]
    if side:
        common += [h]
        return [
            [u, v, b, c, d, k, e, r, s, t, y, w],
            common + [s, t, u + e, v + 5 * r],
            common + [s, t, u - e, v + r],
            common + [t, e, u, v + r],
            common + [t, u - e, v + r, 2 * a + d],
            [
                c,
                k,
                h,
                e - s * t,
                2 * r + (2 * a + d) * s,
                u - e + t * t,
                v - (2 * a + d) * t + r,
                b - d - 2 * e * t,
                w + 2 * e * r,
                y + b * d - 4 * u * r - 4 * w,
            ],
            common + [s - t, e, u, v + r],
        ]
    small = [w, y, t, s, r, b, v, u - e]
    f = (b * c - 2 * r * r) * ((2 * a + b) * s - 2 * e * e) - (
        w - c * s + 2 * e * r
    ) ** 2
    return [
        small + [k],
        small + [c + k],
        [w, t, s, k, c, b * d + y],
        common + [t, e, u, v + r],
        common + [s - t, e, u, v + r],
        [
            t,
            s,
            k,
            c,
            2 * a + d,
            w + 4 * e * r,
            v * e + u * r,
            b * d + 4 * u * r + y - w,
        ],
        [t, k, v + r, u - e, 2 * a + d, b * d + c * s + y - 2 * w, f],
    ]


def chart(equations, side):
    fixed = X.copy()
    fixed[17] = CTX.constant(int(side))
    if not side:
        fixed[5] = ZERO
    eqs = [p.compose(*fixed) for p in equations]
    eqs = [p for p in eqs if p]
    names = [
        str(x)
        for i, x in enumerate(X)
        if i in (0, 1, 2, 3, 6, 9, 10, 15, 16, 19, 20, 22, 24) or (side and i == 5)
    ]
    sets = candidates(side)
    script = f'ring R=0,({",".join(names)}),dp; option(redSB);\n'
    script += "ideal I=" + ",".join(map(str, eqs)) + ";\n"
    script += 'ideal G=std(I);"ideal",size(G),dim(G);\n'
    for i, gen in enumerate(sets, 1):
        script += f"ideal K{i}=std(ideal(" + ",".join(map(str, gen)) + "));\n"
        script += f'"piece",{i},dim(K{i}),size(reduce(G,K{i}));\n'
    script += "ideal J=K1;\n"
    for i in range(2, 8):
        script += f"J=std(intersect(J,K{i}));\n"
    script += """
"basis",size(J);
int i;int j;poly f;
for(i=1;i<=size(J);i++){
    f=J[i];
    for(j=1;j<=3;j++){
        f=reduce(f,G);
        if(f==0){break;}
        f=f*J[i];
    }
    "power",i,j;
}
"END";
quit;
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "bound.sing"
        path.write_text(script)
        out = subprocess.run(
            ["Singular", "-q", str(path)],
            stderr=subprocess.STDOUT,
            stdout=subprocess.PIPE,
            text=True,
            check=True,
        ).stdout
    lines = [
        line.split()
        for line in out.splitlines()
        if line.strip() and not line.lstrip().startswith("//")
    ]
    dims = [2, 4, 4, 4, 4, 4, 4] if side else [4, 4, 7, 4, 4, 5, 6]
    n, m = (125, 74) if side else (189, 41)
    assert lines[:9] == [["ideal", str(n), str(max(dims))]] + [
        ["piece", str(i), str(d), "0"] for i, d in enumerate(dims, 1)
    ] + [["basis", str(m)]], out[:1024]
    assert len(lines) == m + 10 and lines[-1] == ["END"], out[-1024:]
    powers = []
    for i, (key, index, power) in enumerate(lines[9:-1], 1):
        assert key == "power" and int(index) == i
        powers.append(int(power))
    assert Counter(powers) == ({1: 51, 2: 15, 3: 8} if side else {1: 12, 2: 29})
    return dict(
        variables=names,
        equations=len(eqs),
        sha256=Q.digest_polynomials(eqs),
        basis=n,
        candidates=[list(map(str, g)) for g in sets],
        dimensions=dims,
        intersection_basis=m,
        powers=powers,
    )


def compute():
    z, eqs = constraints()
    return dict(
        substitution=list(map(str, z)), side=chart(eqs, True), central=chart(eqs, False)
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: E2 upper bounds in two charts over Q, seven sets each")
