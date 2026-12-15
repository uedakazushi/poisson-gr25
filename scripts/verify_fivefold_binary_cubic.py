#!/usr/bin/env python3
"""The full reduced cubic-plus-five-doublets section and six transverse arcs."""

from argparse import ArgumentParser
from itertools import combinations
import json
import subprocess
import sympy as S

from verify_fivefold_projective_roots import binary, direc, lines, L
from verify_fivefold_shear_exclusions import rank
import verify_fivefold_mixed_exclusions as A

DEST = A.DEST.with_name("fivefold_binary_cubic.json")
z = S.symbols("z:14")
t, u = S.symbols("t u")
r = S.Rational(1, 6)
simple = [0, 1, 1, 0]
double = [0, 1, 0, 0]


def linear(c):
    return double + [x for v in c for x in (v, 0)]


SEEDS = [
    simple
    + [
        t,
        t + r,
        t + 2 * r,
        t - r,
        t + 2 * r,
        t - r,
        t + 2 * r,
        t + 5 * r,
        t - 2 * r,
        t,
    ],
    simple
    + [
        t,
        t - 2 * r,
        t + 2 * r,
        t + 2 * r,
        t + 2 * r,
        t + 2 * r,
        t + 2 * r,
        t + 2 * r,
        t - 2 * r,
        t,
    ],
    linear([t - r, t + r, u, t - 5 * r, t]),
    linear(
        [
            (u + 2 * t) / 3 + S.Rational(1, 9),
            (u + 2 * t) / 3 + S.Rational(4, 9),
            u,
            u,
            t,
        ]
    ),
    linear([u + 4 * r, -u + 2 * t - 4 * r, u, u, t]),
    linear([r, -1 / (4 * t), -3 * r, t, 2 * r]),
]
SUPPORTS = [
    [[44, 49, 74, 81, 92, 112]],
    [[44, 49, 74, 81, 112]],
    [[19, 45, 52, 62, 77, 93]],
    [[62, 93], [55, 86, 88, 99, 104, 119]],
    [[19, 45, 52, 62, 77, 93]],
    [[26]],
]


def orbit_map(row):
    # A GL2 substitution on the cubic requires a determinant on every linear form.
    X, Y = S.symbols("X Y")
    a, b, c, d = S.symbols("a b c d")
    U, V = a * X + b * Y, c * X + d * Y
    f = S.Poly(sum(row[i] * U ** (3 - i) * V**i for i in range(4)), X, Y)
    img = [f.coeff_monomial(X ** (3 - i) * Y**i) for i in range(4)]
    for l, m in zip(row[4::2], row[5::2], strict=True):
        img.extend(
            [(a * d - b * c) * (a * l + c * m), (a * d - b * c) * (b * l + d * m)]
        )
    return img


def fmt(f):
    return str(f).replace("**", "^")


def verify_cover(equations):
    names = ",".join(map(str, z))
    out = []
    for j, row in enumerate(SEEDS, 1):
        img = orbit_map(row)
        vals = [S.cancel(x - v).as_numer_denom() for x, v in zip(z, img, strict=True)]
        graph = ",".join(fmt(a) for a, b in vals)
        den = S.prod(sorted({b for a, b in vals}, key=str))
        out.extend(
            [
                f"ring r{j}=0,(a,b,c,d,t,u,s,{names}),dp;",
                f"ideal I={graph},s*({fmt(den)})-1;",
                "ideal O=eliminate(I,a*b*c*d*t*u*s);",
            ]
        )
    eq = ",".join(fmt(S.Poly(f, *z).clear_denoms()[1].as_expr()) for f in equations)
    out.extend([f"ring r=0,({names}),dp;", f"ideal J=std(ideal({eq}));"])
    for j in range(1, 7):
        dim = 4 if j == 6 else 5
        out.extend(
            [
                f"ideal K{j}=std(imap(r{j},O));",
                f'if(dim(K{j})!={dim}||size(reduce(J,K{j}))!=0){{"FAIL";}}',
            ]
        )
    for i, j in combinations(range(1, 7), 2):
        out.append(
            f'if(size(reduce(K{i},K{j}))==0||size(reduce(K{j},K{i}))==0){{"FAIL";}}'
        )
    out.extend(
        [
            "ideal K=std(intersect(K1,K2,K3,K4,K5,K6));",
            "int i; poly p;",
            'for(i=1;i<=size(K);i++){p=reduce(K[i],J); if(reduce(reduce(p^2,J)^2,J)!=0){"FAIL";}}',
            'print("DONE"+string(size(K)));',
            "quit;",
        ]
    )
    res = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(out) + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    log = res.stdout + res.stderr
    assert "DONE" in log and not any(
        v in log for v in ("FAIL", "?", "halt", "error", "ERROR")
    ), log[:1300]


def compute():
    weights, indices = lines()[2]
    _, rep = binary(2, direc(*weights[:2]), indices)
    blocks = rep["binary_forms"]
    assert [c["degree"] for c in blocks] == [3, 1, 1, 1, 1, 1]
    columns = [
        {i: S.Rational(a) for i, a in e} for group in blocks for e in group["columns"]
    ]

    def euler(terms):
        row = {}
        for a, c in zip(terms, columns, strict=True):
            A.add(row, c, a)
        return A.tidy(row)

    subst = {S.Symbol(f"x{i}"): a for i, a in euler(z).items()}
    equations = [S.expand(f.xreplace(subst)) for f in L.jacobi(indices)]
    verify_cover(equations)
    reports = []
    for j, (row, supp) in enumerate(zip(SEEDS, SUPPORTS, strict=True), 1):
        p = euler(row)
        assert not A.pair(p, p)
        a, b, c = A.arc(99, j, p, supp)
        g, d, h = rank(p, a)
        assert [g, d, h] == [13 if j in (1, 2, 6) else 12, 14, 15]
        reports.append(
            dict(
                piece=j,
                dim=4 if j == 6 else 5,
                seed=list(map(str, row)),
                point=A.encode(p),
                orbit=g,
                saturation=d,
                extended=h,
                first=A.encode(a),
                second=A.encode(b),
            )
        )
    return reports


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    doc = compute()
    if args.write:
        DEST.write_text(json.dumps(doc, indent=2) + "\n")
    else:
        assert doc == json.loads(DEST.read_text())
    print("PASS: six cubic section components and six strictly larger saturations.")
