#!/usr/bin/env python3
"""Eleven-dimensional eigenspace containing the rank-two B-curve.

Reconstruct the eighteen Jacobi equations, certify the seventeen reduced
components by two inclusions up to radical and test their H-saturations.
"""

from argparse import ArgumentParser
from itertools import combinations
import json
import sympy as S

from verify_fivefold_nonvertical_e5 import (
    A,
    E,
    F,
    P,
    Q,
    V,
    lie,
    pfaffian,
    curve,
    t,
    col,
    bracket,
    orbit,
    evaluate,
    rank,
)
from verify_fivefold_omega8_samples import L
from verify_fivefold_qstar_pf_bound import run_singular

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_b_weight.json")
J = [14, 27, 42, 47, 55, 86, 88, 91, 99, 104, 119]
a, b, c, d, e, f, g, h, i, j, k = X = S.symbols("a b c d e f g h i j k")
LEFT = (a, b, c, d, h)
RIGHT = (e, f, g, i, j, k)
PRIMES = [
    RIGHT + (c + d + h, 2 * a - d),
    LEFT + (i - 2 * j - k, g + 2 * j + k, e - j - k),
    LEFT + (g + 2 * j + k, f + k, e - j - k),
    (
        j + 2 * k,
        3 * i - k,
        2 * d + h,
        2 * b + 7 * h,
        g + 2 * j + k,
        f + k,
        e - j - k,
        c + d + h,
        2 * a - d,
    ),
    RIGHT + (c + d + h, 2 * b + d),
    (k, j, i, h, g, e, d, c, b),
    (
        2 * d * j - h * j + d * k - h * k,
        i - 2 * j - k,
        g + 2 * j + k,
        3 * f + 6 * j + 5 * k,
        e - j - k,
        c + d + h,
        2 * b + d,
        3 * a - 2 * d + h,
    ),
    RIGHT + (2 * b - c - h, 2 * a + c + h),
    (
        4 * d * j - 5 * h * j + 2 * d * k - 3 * h * k,
        i - 2 * j - k,
        g + 2 * j + k,
        f + 3 * j + 2 * k,
        e - j - k,
        c + 2 * d - h,
        b + d - h,
        a - d + h,
    ),
    RIGHT + (2 * b + d, 2 * a - d),
    (
        c * j - 3 * h * j - 2 * h * k,
        i + j,
        g + 2 * j + k,
        f + k,
        e - j - k,
        d - 2 * h,
        b + h,
        a - h,
    ),
    (
        -3 * h * j + 2 * b * k + h * k,
        3 * i - k,
        3 * g + k,
        f + k,
        3 * e - 2 * k,
        d - 2 * h,
        c + 3 * h,
        a - h,
    ),
    LEFT + (g + i, f + k, 2 * e - i - k),
    (
        d * j + h * j + d * k - h * k,
        2 * i - j - k,
        2 * g + j + k,
        f + k,
        4 * e - j - 3 * k,
        2 * c + d + 4 * h,
        2 * b + d,
        2 * a - d,
    ),
    LEFT + (k, j, i, g, f),
    (j, i, g, f, e, d - 2 * h, b + h, a - h),
    LEFT + (i * i + g * k, j, f + i, e - i),
]
AT = dict(zip(X, [7, 19, 5, 11, 23, 13, 29, 17, 29, 3, 2]))


def equations():
    full = A.pullback(5, S.diag(a, b, h, 1 / a, 1 / b), dict.fromkeys(range(126), 1))
    assert (
        sorted(
            idx
            for idx, x in full.items()
            if not S.cancel(a * b * x.subs(h, a * b**2) - 1)
        )
        == J
    )
    for idx, x in zip(J, X):
        assert S.cancel(full[idx] - (b / h if x in LEFT else 1 / (a * b))) == 0
    pairs = list(combinations(range(len(J)), 2))
    cols = [bracket(E[J[i]], E[J[j]]) for i, j in pairs]
    assert all(not bracket(E[idx], E[idx]) for idx in J)
    mons = S.Matrix([X[i] * X[j] for i, j in pairs])
    keys = sorted(set().union(*cols))
    mat = S.Matrix([[co.get(key, 0) for co in cols] for key in keys])
    basis, piv = mat.rref()
    assert len(piv) == 18
    return [S.factor(x) for x in (basis * mons)[: len(piv), 0]]


def parameterization(prime):
    linear = [p for p in prime if S.total_degree(p) == 1]
    quad = [p for p in prime if S.total_degree(p) == 2]
    assert len(quad) <= 1 and len(quad) + len(linear) == len(prime)
    assert S.Matrix(linear).jacobian(X).rank() == len(linear)
    row = list(S.linsolve(linear, X))[0]
    if quad:
        q = S.factor(quad[0].subs(dict(zip(X, row))))
        assert S.hessian(q, X).rank() >= 3
        y = next(z for z in X if S.degree(q, z) == 1)
        v = S.solve(q, y)[0]
        row = [S.factor(x.subs(y, v)) for x in row]
    sub = dict(zip(X, row))
    assert all(not S.cancel(f.subs(sub)) for f in prime)
    for other in PRIMES:
        if other != prime:
            assert any(S.cancel(f.subs(sub)) for f in other)
    return row


def polynomial_list(polys):
    return ",".join(str(S.expand(p)).replace("**", "^") for p in polys)


def decomposition(eqs):
    script = "ring R=0,(a,b,c,d,e,f,g,h,i,j,k),dp;option(redSB);\n"
    script += "ideal G=std(ideal(" + polynomial_list(eqs) + "));\n"
    script += "ideal T=1;\n"
    for prime in PRIMES:
        script += "T=std(intersect(T,ideal(" + polynomial_list(prime) + ")));\n"
    script += """
"CHECK",size(reduce(G,T)),size(T);
int m;int r;int err;poly p;
for(m=1;m<=size(T);m++){
  p=T[m];
  for(r=1;r<=8;r++){
    p=reduce(p,G);
    if(p==0){break;}
    p=p*T[m];
  }
  "POWER",m,r;
}
"END";
quit;
"""
    out = run_singular(script)
    assert out[0][:2] == ["CHECK", "0"] and out[-1] == ["END"]
    assert len(out) == 2 + int(out[0][2])
    powers = []
    for idx, line in enumerate(out[1:-1], 1):
        assert line[:2] == ["POWER", str(idx)] and 1 <= int(line[2]) <= 8
        powers.append(int(line[2]))
    return powers


def tensor(row):
    return V.combine({i: F(str(x.subs(AT))) for i, x in zip(J, row) if x.subs(AT)}, E)


def span(cols):
    obj = L.Span()
    for idx, x in enumerate(cols):
        obj.add(x, idx)
    return obj


def test(idx):
    prime = PRIMES[idx - 1]
    row = parameterization(prime)
    y = tensor(row)
    assert not bracket(y, y)
    O = orbit(y)
    extra = [col(tensor([v.diff(x) for v in row])) for x in X]
    pf = [len(pfaffian(y, *p)) for p in combinations(range(5), 4)]
    orb = len(span(O))
    assert orbit_matrix(row).rank() == orb
    sat = len(span(O + extra))
    assert (
        orb
        == [12, 12, 12, 14, 12, 13, 13, 12, 13, 12, 13, 13, 12, 13, 9, 13, 13][idx - 1]
    )
    assert sat == ({6: 13, 15: 9}.get(idx, 14))
    assert sat == orb + len(X) - len(prime) - (
        1 if idx in (1, 2, 3, 5, 8, 10, 13, 15, 17) else 2
    )
    report = dict(
        prime=list(map(str, prime)),
        parameters=list(map(str, row)),
        G=orb,
        saturation=sat,
        pfaffians=pf,
    )
    if idx in (4, 7):
        report.update(
            orbit=rank(O, orb),
            family=rank(O + extra, sat),
            evaluation=rank(evaluate(O + extra), 10),
            Jacobi=rank([bracket(y, z) for z in E], 112),
        )
    return report


def orbit_matrix(row):
    point = S.SparseMatrix(126, 1, {(i, 0): x for i, x in zip(J, row) if x})
    return S.Matrix.hstack(*(mat * point for mat in A.lie_actions(5)))


SUPPORTS = {
    9: ([93, 19, 45, 62, 77, 52, 11, 21], [23, 13, 15, 10, 41, 56]),
    11: ([56, 13, 23, 15, 10, 41], []),
    12: ([93, 52, 19, 21, 62, 77, 45], [23, 13, 15, 10, 41, 56]),
    16: ([41], []),
}


def bilinear(x, y):
    ans = {}
    for p, b in x.items():
        for q, d in y.items():
            for r, v in bracket(E[p], E[q]).items():
                ans[r] = ans.get(r, 0) + b * d * S.Rational(str(v))
    return {r: S.factor(v) for r, v in ans.items() if S.cancel(v)}


def solve(z, inds, target):
    cols = [bilinear(z, {idx: 1}) for idx in inds]
    mat = S.Matrix(
        [
            [y.get(r, 0) for y in cols] + [-target.get(r, 0)]
            for r in sorted(set().union(target, *cols))
        ]
    )
    if not inds:
        assert not target
        return {}
    rows = list(mat.subs(AT).T.rref()[1])
    assert len(rows) == len(inds)
    M = mat[rows, :]
    sol = M[:, :-1].inv(method="DM") * M[:, -1]
    return {i: S.factor(v) for i, v in zip(inds, sol)}


def lift(idx):
    row = parameterization(PRIMES[idx - 1])
    z = dict(zip(J, row))
    first, second = SUPPORTS[idx]
    x = {first[0]: S.Integer(1)}
    x.update(solve(z, first[1:], bilinear(z, x)))
    assert not bilinear(z, x)
    rhs = {r: v / 2 for r, v in bilinear(x, x).items()}
    y = solve(z, second, rhs)
    assert bilinear(z, y) == {r: S.factor(-v) for r, v in rhs.items()}
    assert not bilinear(x, y) and not bilinear(y, y)
    tang = V.combine({i: F(str(v.subs(AT))) for i, v in x.items()}, E)
    cols = orbit(tensor(row)) + [col(tensor([v.diff(x) for v in row])) for x in X]
    out = rank(cols + [col(tang)], 15)
    return dict(
        first={str(k): str(v) for k, v in x.items()},
        second={str(k): str(v) for k, v in y.items()},
        minor=out,
    )


def compare_B():
    bcurve = curve()[0]
    sub = {x: bcurve[idx] for idx, x in zip(J, X)}
    assert all(S.cancel(p.subs(sub)) == 0 for p in PRIMES[13])
    assert sub[j] == 9 + t and sub[k] == 5 and sub[h] == -7
    return {str(q): str(y) for q, y in bcurve.items()}


def compute():
    eqs = equations()
    return dict(
        indices=J,
        equations=list(map(str, eqs)),
        powers=decomposition(eqs),
        rows=[test(idx) for idx in range(1, 18)],
        lifts={str(idx): lift(idx) for idx in SUPPORTS},
        B=compare_B(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print("PASS: seventeen B-weight loci, two smooth components and four deformations.")
