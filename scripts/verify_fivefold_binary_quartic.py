#!/usr/bin/env python3
"""SL2 row zero with at least three distinct roots of the binary quartic."""
from argparse import ArgumentParser
import json
import subprocess
import sympy as S
import verify_fivefold_b_local as B
import verify_fivefold_mixed_smooth as M
import verify_fivefold_projective_roots as R
from verify_fivefold_shear_exclusions import rank as symbolic_rank
from verify_fivefold_b_weight import bilinear
from verify_fivefold_nonvertical_e5 import A, E, F, at, bracket, col, evaluate, orbit, rank, t

CERTIFICATE = R.CERTIFICATE.with_name("fivefold_binary_quartic.json")
SOURCE = json.loads(R.CERTIFICATE.read_text())["0"]
X = S.symbols("x0:126")
Q = S.Rational
z, d, c, f, h, l, m, r, s = S.symbols("z d c f h l m r s")
D = [h, l, m, c, f, r, s, d]
T = list(S.symbols("y5:16"))


def to_euler(coeffs):
    forms = SOURCE["binary_forms"]
    assert [g["degree"] for g in forms] == [4, 2, 2, 2, 0, 0]
    ans = dict.fromkeys(SOURCE["indices"], S.Integer(0))
    columns = [block for g in forms for block in g["columns"]]
    for scalar, block in zip(coeffs, columns, strict=True):
        for i, value in block:
            ans[i] += scalar*Q(value)
    return {i: S.expand(v) for i, v in ans.items()}


def equations(row):
    sub = {X[i]: v for i, v in row.items()}
    fs = [S.expand(S.sympify(poly).xreplace(sub)) for poly in SOURCE["jacobi"]]
    return [w for w in fs if w]


def four(j):
    deriv = 3*z**2-2*(d+1)*z+d
    L, H = {
        1: (z**2+c*z+f, deriv),
        2: (z**2+c*z-d, deriv+f*(z-1)*(z-d)),
        3: (z**2+2*(d-1)*z-d, deriv+(z-d)*(c*z+f)),
    }[j]
    K = h*z**2+l*z+m
    P = K+L/2-H
    Q0 = K+L/4-H
    coeffs = [0, 1, -1-d, d, 0]
    coeffs.extend(S.Poly(P, z).all_coeffs())
    coeffs.extend(S.Poly(Q0, z).all_coeffs())
    return to_euler(coeffs+[h, l, m, r, s])


FOUR = {
    1: [],
    2: [[d+1, s, r, f+2, c, l]],
    3: [
        [6*s-2*d+1, r, f-1, c+2, 2*h*d+l],
        [6*s+d+1, r, f-1, c+3, 2*h*d+l*(d+1)+2*m],
        [6*s+d-2, r, f-2, c+3, l*d+2*m],
    ],
}
THREE = [
    "6*y15+1,y14,y12,y10-y13,2*y9+1,4*y8-4*y11-1,y7-y13,y6,2*y5-2*y11+1",
    "6*y15+1,y14,y13,y12,y10,2*y9-1,y7,y6,4*y5-4*y8-1",
    "6*y15+1,y14,y12,y10-y13,2*y9-1,4*y8-4*y11+3,y7-y13,y6,2*y5-2*y11+1",
    "6*y15+1,y14,y12+2*y13,y10-y13,2*y9+4*y13+1,4*y8-4*y11-1,y7-y13,y6+2*y13,2*y5-2*y11-1",
    "6*y15+1,y14,y12+2*y13,y10-y13,2*y9+4*y13-1,4*y8-4*y11-1,y7-y13,y6+2*y13,2*y5-2*y11-1",
    "6*y15+1,2*y14+1,y13,y10,2*y9-2*y12+1,4*y8-4*y11-1,y7,y6-y12+1,2*y5-2*y11-1",
    "3*y15-1,y14,2*y11+y12,y10-y13,2*y9-2*y12-1,4*y8+2*y12+3,y7-y13,y6-y12-1,2*y5+y12+1",
    "3*y15-1,y14,2*y11+y12,y10-y13,2*y9-2*y12-1,4*y8+2*y12-1,y7-y13,y6-y12-1,2*y5+y12+1",
    "3*y15-1,y14,y13,y10,2*y9-2*y12+1,4*y8-4*y11-1,y7,y6-y12+1,2*y5-2*y11-1",
    "12*y15-1,4*y14+1,y13,y10,y9-y12+1,4*y8-4*y11-3,y7,y6-y12+1,2*y5-2*y11-1",
    "12*y15-1,4*y14+1,y13,y10,y9-y12+1,4*y8-4*y11-1,y7,y6-y12+1,2*y5-2*y11-1",
    "12*y15-1,4*y14+1,y13,2*y11+y12,y10,y9-y12+2,2*y8+y12-2,y7,y6-y12+2,2*y5+y12-2",
    "12*y15+11,4*y14-3,y13,y12,y11,y10,y9+1,2*y8-1,y7,y6,y5",
]

def polynomials(seq):
    return ",".join(str(S.expand(e)).replace("**", "^") for e in seq)


def cover(row, variables, gs):
    eq = [S.Poly(x, *variables).clear_denoms()[1].as_expr() for x in equations(row)]
    extra = ",w*d*(d-1)-1" if d in variables else ""
    names = polynomials(variables)
    text = [
        f"ring R=0,({names},w),dp;option(redSB);",
        f"ideal J=std(ideal({polynomials(eq)}{extra}));",
        "ideal K=1;",
    ]
    for g in gs:
        text.append(f"K=intersect(K,ideal({polynomials(g)}));")
    text += [
        "K=std(K);int i;int j;poly p;",
        "for(i=1;i<=size(K);i++){",
        " p=reduce(K[i],J);",
        " for(j=1;j<=8;j++){if(p==0){break;}p=reduce(p*K[i],J);}",
        ' "POWER",j;',
        '}"DONE";quit;',
    ]
    ans = subprocess.run(["Singular", "-q"], input="\n".join(text)+"\n",
                         capture_output=True, text=True, check=True)
    lines = [x.split() for x in (ans.stdout+ans.stderr).splitlines()
             if x and not x.startswith("//")]
    assert lines[-1] == ["DONE"] and all(x[0] == "POWER" for x in lines[:-1]), lines[:8]
    powers = [int(x[1]) for x in lines[:-1]]
    assert powers and max(powers) <= 8
    return powers


def charts():
    whole = to_euler([0, 1, -1-d, d, 0]+T)
    a, _, _, b, _, _, h0 = T[:7]
    product = (4*a-4*b-1)*(h0+a-2*b+1)
    assert S.expand(-product/2) in equations(whole)
    for j in [1, 2, 3]:
        yield str(j), four(j), D, FOUR[j]
    yield "double", to_euler([0, 1, -1, 0, 0]+T), T, [
        [S.sympify(x) for x in line.split(",")] for line in THREE
    ]


ARCS = [{7: 1}, {0: 1, 6: -d}, {0: 1, 6: d}, {0: 1, 6: -d},
        {0: 1}, {9: 1}, {0: 1}, {0: 1}, {0: 1}, {0: 1},
        {6: 1, 7: 1}, {6: 1, 7: 1}, {0: 1}, {0: 1}, {0: 1}, {}, {26: 1}]


def graph(row, variables, g):
    if variables == D:
        if g[0] == d+1:
            unknowns = [d, s, r, f, c, l]
        else:
            unknowns = [s, r, f, c, l if g[-1] == 2*h*d+l else m]
        assert S.Matrix(g).jacobian(unknowns).det().is_number
    else:
        unknowns = T
    values, = S.linsolve(g, unknowns)
    sub = dict(zip(unknowns, values))
    assert all(not S.expand(w.xreplace(sub)) for w in g)
    ans = {i: S.expand(w.xreplace(sub)) for i, w in row.items()}
    assert not equations(ans)
    return {i: w for i, w in ans.items() if w}


def family(key, g, p):
    arc = ARCS[key]
    assert not bilinear(p, arc) and not bilinear(arc, arc)
    dims = symbolic_rank(p, arc)
    assert dims[2]-dims[1] == int(bool(arc))
    assert dims[0] == (14 if key == 16 else 13 if key in (5, 15) else 12)
    assert dims[1] == (15 if key in (1, 2, 3, 5) else 14)
    return dict(number=key, ideal=list(map(str, g)), ranks=dims,
                euler={str(i): str(v) for i, v in p.items()},
                arc={str(i): str(v) for i, v in arc.items()})


def quartic(t):
    return {k: v/4 for k, v in {
        3: -S.Integer(1), 10: -S.Integer(1), 13: 5-2*t, 15: 5-2*t, 16: 6-2*t,
        23: 3-2*t, 24: 3-2*t, 41: 3-2*t, 56: -2*t, 57: -2*t,
    }.items()}


def new_component():
    p = quartic(t)
    y = at(p, 3)
    F0 = orbit(y)+[col(at(p, 3, True))]
    e = M.e
    R0 = S.diag(S.Matrix([[1, 0], [1, -1]]), 1, S.Matrix([[-1, -1], [0, 1]]))
    X0 = e(3, 1)+e(4, 0)-e(3, 0)
    assert R0**2 == S.eye(5) and A.pullback(5, R0, p) == p
    assert R0*X0*R0 == X0 and R0*e(2, 0)*R0 == e(2, 0)
    M.kill(p, [X0])
    M.kill(quartic(Q(5, 4)), [X0, e(2, 0)])
    q0 = M.clear(quartic(t+2))
    O = B.convert(orbit(q0))
    J = B.convert([bracket(q0, e0) for e0 in E])
    roots, minors = set(), []
    for mat, r0 in [(O, 13), (J, 112)]:
        a, a1 = B.minor(mat, r0)
        b, b1 = B.minor(mat, r0, reverse=True)
        minors.append([a1, b1])
        for v, _ in a.gcd(b).factor()[1]:
            assert v.degree() == 1
            roots.add(-v[0]/v[1])
    ranks = {str(x+2): [len(B.span(B.sample(mat, x))) for mat in [O, J]]
             for x in sorted(roots)}
    assert [k for k, v in ranks.items() if v[0] != 13] == ["5/4"]
    assert ranks["5/4"] == [12, 109]
    assert {k: v[1] for k, v in ranks.items() if v[1] != 112} == {
        "-1/4": 111, "1/4": 111, "3/4": 111, "1": 111, "5/4": 109,
        "3/2": 111, "7/4": 108, "9/4": 111, "11/4": 110, "13/4": 110,
    }
    return dict(family=rank(F0, 14), eval=rank(evaluate(F0), 9), ranks=ranks, minors=minors)


def compute():
    records, powers = [], {}
    for name, row, variables, ideals in charts():
        powers[name] = cover(row, variables, ideals)
        assert max(powers[name]) <= (2 if name == "double" else 1)
        for g in ideals:
            p = graph(row, variables, g)
            if len(records) == 15:
                assert {k: v.subs(T[7], t) for k, v in p.items()} == quartic(t)
            records.append(family(len(records), g, p))
    return dict(charts=records, powers=powers, Q14=new_component())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2)+"\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print("PASS: seventeen binary quartic families, sixteen extensions, one component.")
