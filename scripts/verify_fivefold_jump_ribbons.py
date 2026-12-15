#!/usr/bin/env python3
"""Three double orbit closures, and the two transverse triple crossings."""

from argparse import ArgumentParser
import json
import sympy as S
from verify_fivefold_jump_double import (
    A, DEST as BASE, E, F, J, M17, R17, X17, Z, at, bracket, col, e, evaluate,
    orbit, rank, stabilizer, t,
)
from verify_fivefold_nonvertical_e5 import curve

DEST = BASE.with_name("fivefold_jump_ribbons.json")
FIRST = F(-5, 3)
SECOND = F(-1, 9)
V2 = {101: 1, 53: -7, 94: 5, 51: -5, 83: -10}
YDATA = {
    13: ("-2/3", "-1/3", "0"),
    14: ("-1/2", "-1/2", "-1/2"),
    15: ("-1", "0", "1"),
}
A1 = {93: -1, 62: 1}
D1 = {114: F(-7, 20)}
A2 = {19: F(171, 22), 52: -F(171, 11), 45: -F(135, 11), 39: -F(1863, 176),
      82: -9, 46: F(1053, 88), 77: -F(639, 22), 93: F(144, 11), 62: -F(144, 11)}
B2 = {12: -F(1215, 32), 18: F(1053, 88), 38: -F(3645, 352),
      58: -F(1215, 44), 40: F(79947, 1408), 76: -F(2997, 88)}
C2 = {8: -F(80919, 5632)}


def add(*rows):
    out = {}
    for row in rows:
        for i, c in row.items():
            out[i] = out.get(i, 0)+c
    return {i: c for i, c in out.items() if c}


def encode(row):
    return {str(i): str(v) for i, v in sorted(row.items())}


def crossing(r, U, V, a, b, c, d, delta):
    p0 = M17(Z, r, Z)
    s0 = R17(Z, r, Z)
    p, s = at(p0), at(s0)
    h = at(M17(Z, t, Z), r, derivative=True)
    x, y = at(U), at(V)
    O = orbit(p)
    jac = [bracket(p, v) for v in E]
    assert not bracket(p, p)
    assert all(not bracket(p, v) for v in [h, s, x, y])
    assert not bracket(x, x) and not bracket(y, y)
    # Exact first-order thickening over the x-axis.
    tower = [V, a, b, c]
    for before, after in zip(tower, tower[1:]+[{}]):
        assert not add(bracket(x, at(before)), bracket(p, at(after)))
    obs = [bracket(s, s), bracket(h, x), bracket(h, y), bracket(s, x), bracket(s, y)]
    if delta:
        second = [U, add(a, {i: delta*v for i, v in s0.items()}), d]
        for before, after in zip(second, second[1:]+[{}]):
            assert not add(bracket(y, at(before)), bracket(p, at(after)))
    else:
        obs.append(bracket(y, at(a)))
    result = dict(r=str(r), U=encode(U), V=encode(V), A=encode(a), B=encode(b),
                  C=encode(c), D=encode(d), delta=str(delta), G=rank(O, 13),
                  tangent=rank(O+[col(v) for v in [h, s, x, y]], 17),
                  J=rank(jac, 109), obstruction=rank(jac+obs, 109+len(obs)))
    return result


def check_open(i, r, shift, extra):
    row = add(M17(Z, r, Z), shift)
    p, w = at(row), at(extra)
    assert not bracket(p, p) and not bracket(p, w)
    O = orbit(p)
    jac = [bracket(p, v) for v in E]
    data = stabilizer(row, X17, YDATA[i])
    a, b, rho = S.symbols("a b rho")
    diag = S.diag(a, b, rho, 1/a, 1/b)
    pull = A.pullback(5, diag, row)
    assert set(pull) == set(row)
    char = {13: a**2/b**4, 14: b**3/a**3, 15: b**2}[i]
    for j, coeff in row.items():
        assert S.cancel(pull[j].subs(rho, b**2/a)-coeff*a*b*(char if j in shift else 1)) == 0
    return dict(row=encode(row), transverse=encode(extra), G=rank(O, 14),
                H=rank(O+[col(p)], 14), tangent=rank(O+[col(w)], 15), J=rank(jac, 111),
                obstruction=rank(jac+[bracket(w, w)], 112),
                evaluation=rank(evaluate(O), 10), character=str(char), stabilizer=data)


def compare():
    b4 = {i: S.cancel(S.sympify(v).subs(t, F(-144, 11))) for i, v in curve()[0].items()}
    b4[122] = 1
    g = e(4, 0)+e(3, 1)+e(2, 2)-e(1, 3)-e(0, 4)
    assert g.T*J*g == J
    b = S.sqrt(F(-315, 11))
    a = -11/(45*b)
    D = S.diag(a, b, b**3, 1/a, 1/b)
    target = add(M17(Z, SECOND, Z), V2)
    assert A.pullback(5, g*D, b4) == target
    p, v = S.symbols("p v")
    N = e(0, 1)+e(1, 0)+e(2, 2)+e(3, 4)+e(4, 3)
    L = S.eye(5)+p*e(2, 0)+v*e(2, 1)
    q14 = add(M17(Z, FIRST, Z), {72: 1})
    pull = A.pullback(5, L, q14)
    assert pull[12] == p and pull[37] == v
    assert A.pullback(5, N*L, q14)[59] == 1
    q15 = add(M17(Z, SECOND, Z), {9: 1})
    assert A.pullback(5, S.eye(5)+p*e(4, 1), q15)[6] == 8*p/9
    return dict(b4_target=encode(target), b_squared=str(b**2))


def compute():
    U, V = {26: Z}, {72: Z}
    delta = -F(1, 60)
    correction = {j: v*delta for j, v in R17(Z, FIRST, Z).items()}
    return dict(
        first=crossing(FIRST, U, V, A1, {}, {}, D1, delta),
        second=crossing(SECOND, {9: Z}, V2, A2, B2, C2, {}, 0),
        J13=check_open(13, FIRST, U, add(V, A1)),
        J14=check_open(14, FIRST, V, add(U, A1, correction, D1)),
        J15=check_open(15, SECOND, {9: Z}, add(V2, A2, B2, C2)),
        comparisons=compare(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = compute()
    if args.write:
        DEST.write_text(json.dumps(data, indent=2)+"\n")
    else:
        assert json.dumps(data, indent=2)+"\n" == DEST.read_text()
    print("PASS: J13-J15 double orbits and the two completed crossings")
