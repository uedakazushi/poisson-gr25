#!/usr/bin/env python3
"""第六行の四関数から得る二錐と L5 の一致を有理数上で検算する。"""

import json
from math import prod

import sympy as s
from flint import fmpz_mat

import polyvectors as P
import verify_sixfold_nonclosed_arcs as arcs


# 基底の順は (u0,u1,x,y,z)。一般の直線上で (u0,u1)=(r,1) とする。
h, k, l, m, p, q, r = s.symbols("h k l m p q r")
CHART = h, k, l, m, p, q
LINE = h*r + k, l*r + m, p*r + q

# polyvectors.B の添字は 0 から始める。倍率込みで L5 に合わせる。
COEFFICIENTS = {
    3: 1, 18: -2, 29: -1, 39: 2, 54: 1, 59: 2, 99: 2, 108: -1,
    115: -2, 129: 1, 135: -2, 160: 1, 166: -2, 171: -1, 188: 1,
    211: 1, 225: 2, 261: 4, 270: -1,
}


def cone_pair():
    """四関数の Hamilton 場を列とし、その逆行列で方向二錐を計算。"""
    S, w, v = s.symbols("S w v")
    B = w*v - 1
    base = (r, S, w, v)
    functions = s.Matrix([
        S, -r + S*(r*w**2 + 2*v/r), -1/r + S*(v**2/r**2 + 2*w), S/r,
    ])
    eta = s.diag(s.Matrix([[0, r*S], [-r*S, 0]]),
                 s.Matrix([[0, -B/2], [B/2, 0]]))
    # (r,S,w,v) -> (r,x,y,z)。J はこの座標変換の微分。
    J = s.Matrix([r, r*w, v, S*B**2 - r*w**2 - v**2]).jacobian(base)
    x, y, z = s.symbols("x y z")
    e, Q = r*z + x**2 + r*y**2, x*y - r

    def affine(expr):
        return s.cancel(s.cancel(expr).xreplace({S: r*e/Q**2, w: x/r, v: y}))

    eta_affine = (J*eta*J.T).applyfunc(affine)
    V = (J*eta.T*functions.jacobian(base).T).applyfunc(affine)
    # 行列の反転前に共通分母を払う。xi は e^2 V^{-1}(1,h,l,p)。
    W = (V*(Q**2/e)).applyfunc(s.cancel)
    assert s.expand(W.det(method="domain-ge") - e*Q**3) == 0
    X = (W.inv(method="DM")*(e*Q**2)).applyfunc(s.cancel)
    assert (X*W - s.eye(4)*(e*Q**2)).applyfunc(s.expand).is_zero_matrix
    x0, x1, x2, x3 = X*s.Matrix([1, h, l, p])

    change = dict(zip((x, y, z), LINE))
    # 元の二錐への共通倍率は e^3/Q^2。
    first = s.cancel((x0*x2 - x1**2)/(e*Q**2))
    second = s.cancel((x1*x3 - x2**2)/(e*Q**2))
    assert s.denom(first) == s.denom(second) == 1

    # 点を直線方向に動かす微分。符号は各場を {s_i,-} で取る規約。
    def along(F):
        return s.expand(F.diff(r) + h*F.diff(x) + l*F.diff(y) + p*F.diff(z))

    wronskian = second*along(first) - first*along(second)
    middle = s.cancel(functions.applyfunc(affine).dot(s.Matrix([x0, x1, x2, x3])))
    assert s.expand(e**2*wronskian + x1*first**2
                    - middle*first*second + x2*second**2) == 0
    A = s.expand(first.xreplace(change))
    C = s.expand(second.xreplace(change))
    a = h*k*m**2 + h*k*q - k**3 - k**2*l*m - k**2*p - l**2 - l*m**2 - l*q
    b = -h*k**2 + h*k*l*m - k**2*l**2 + k*l - l**2*m
    c = -h**2*k + h**2*l*m - h*k*l**2 - k**2 - k*p - l**3 - l**2*q + l*m*p
    assert s.expand(A - a - r*b) == s.expand(C - b - r*c) == 0
    f = s.expand(b*b - a*c)
    assert f != 0 and s.expand(C*A.diff(r) - A*C.diff(r) - f) == 0
    assert s.expand(s.Matrix([a, c]).jacobian([p, q]).det() + b) == 0
    assert s.gcd(a, b) == s.gcd(c, b) == 1
    assert f.xreplace({h: 0, l: 0, m: 0, p: 0, q: 0}) == -k**5
    return A, C, f, eta_affine.xreplace(change)


def polynomial(d):
    return sum(c*prod(t**n for t, n in zip(CHART, monomial))
               for monomial, c in d.items())


def check_sections(A, C):
    """A*, B* を Plücker 二次式と点の一次式の積に直す。"""
    minors = dict(zip(P.plucker_pairs, map(polynomial, P.plucker)))
    u, v = minors[0, 2], minors[0, 3]
    H, L = minors[1, 2], minors[1, 3]
    x, y, _ = LINE
    first = (-x*u**2 + y*(u*minors[2, 3] + L*v)
             + u*minors[2, 4] - L**2 + L*minors[0, 4] - r*u*L)
    second = (x*(H*u - L*minors[2, 3]) - y*L**2 - u*L
              + r*(-u**2 + u*minors[1, 4] + L*minors[3, 4]))
    assert s.expand(first - A) == s.expand(second - C) == 0


def rank(tensors):
    """整数係数列の有理数体上の階数。有限体での下界には依存しない。"""
    columns = [P.sparse_column(t) for t in tensors]
    rows = sorted(set().union(*columns))
    return fmpz_mat([[column.get(row, 0) for column in columns] for row in rows]).rank()


def poisson(f):
    assert len(COEFFICIENTS) == 19
    pi = [{} for _ in P.pairs]
    for i, coefficient in COEFFICIENTS.items():
        pi = P.badd(pi, P.B[i], coefficient)
    assert not any(P.linearized(pi, pi))
    assert s.expand(polynomial(P.bivector_pfaffian(pi)) - 4*f) == 0
    derivatives = [P.lie_derivative(V, pi) for V in P.vectors]
    assert rank(derivatives) == 24 and rank(derivatives + [pi]) == 25
    ambient = rank(P.B)
    jac_rank = rank(P.linearized(pi, t) for t in P.B)
    assert (ambient, jac_rank, ambient - jac_rank) == (252, 227, 25)
    return pi


def check_flag(pi, A, C, eta):
    """旗の開座標で、二錐の比を中心とする持上げから底の括弧を戻す。"""
    matrix = s.Matrix([[polynomial(P.entry(pi, i, j)) for j in range(6)]
                       for i in range(6)])
    # 最後の座標 r と他の六座標の括弧。
    mixed = 2*s.Matrix([0, 0, 0, 0,
        h**2*r + h*k + k*r + l**2*r**2 + l*m*r - l + p*r,
        h*k*r + k**2 - k*r**2 + l*m*r**2 + l*r + m**2*r + q*r,
    ])
    beta = matrix.row_join(-mixed).col_join(mixed.T.row_join(s.zeros(1, 1)))
    assert max(s.degree(x, r) for x in mixed if x) <= 2
    variables = (*CHART, r)
    theta = s.Matrix([C*A.diff(t) - A*C.diff(t) for t in variables])
    assert (beta*theta).applyfunc(s.expand).is_zero_matrix
    J = s.Matrix([r, *LINE]).jacobian(variables)
    assert (J*beta*J.T - 2*eta).applyfunc(s.expand).is_zero_matrix


def check_L5(pi):
    """既存の証明書から L5 だけを読み、対角行列の作用を直接比較。"""
    data = json.loads(arcs.DEST.read_text())["arcs"]["L5"]
    assert (data["axis"], data["d"], data["m"]) == (20, 1, 1)
    assert arcs.ROWS[5][0] == data["axis"] and arcs.ROWS[5][-1][-1] == data["m"]
    blocks = arcs.wtparts(data["axis"])[1]
    columns = blocks[5] + blocks[10]
    coeffs = [s.Rational(c) for c in data["v5"] + data["v10"]]
    assert len(coeffs) == len(columns) and all(c.is_integer for c in coeffs)
    target = P.badd(arcs.point(5), arcs.lin(columns, list(map(int, coeffs))))
    source, dest = arcs.section(pi), arcs.section(target)
    weights = sorted(source)
    assert weights == sorted(dest) == list(map(tuple, data["support"]))
    assert len(weights) == 11
    basis = list(map(tuple, data["basis"]))
    assert all(w in source for w in basis)
    D = s.Matrix([w[:-1] for w in basis])
    assert abs(D.det()) == 5
    exponents = s.Matrix([w[:-1] for w in weights])*D.inv()
    assert all(x.is_integer for x in exponents)

    diagonal = (2, -2, 2, 2, 1)

    def character(w):
        return prod(s.Integer(a)**n for a, n in zip(diagonal, w, strict=True))

    half = s.Rational(1, 2)
    assert list(map(character, basis)) == [-1, 1, half, -half]
    for w in weights:
        assert sum(w) == 0
        assert arcs.coeff_ratio(source[w], dest[w]) == character(w)
    # 対角行列の座標への作用からも全係数を直接確認する。
    coord = [s.Rational(diagonal[i + 2], diagonal[j])
             for i in range(3) for j in range(2)]
    for index, (i, j) in enumerate(P.pairs):
        image = {u: c*coord[i]*coord[j]/prod(t**n for t, n in zip(coord, u))
                 for u, c in pi[index].items()}
        assert image == target[index]


def main():
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    A, C, f, eta = cone_pair()
    check_sections(A, C)
    pi = poisson(f)
    check_flag(pi, A, C, eta)
    check_L5(pi)
    print("Verified A*=a+rb, B*=b+rc, Pf=4(b^2-ac), Jacobi=0 and the flag lift.")
    print("Orbit 24, scaled orbit 25, tangent 25. L5 via diag(2,-2,2,2,1).")


if __name__ == "__main__":
    main()
