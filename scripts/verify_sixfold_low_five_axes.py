#!/usr/bin/env python3
"""Schubert coefficients of the six nonclosed orbits, over the rationals."""
import sympy as S
from polyvectors import B, Z, entry, mul, add, badd
from verify_sixfold_axis_linear import point

# (v_5, denominator, numerator of v_10, a, b) from eq:sixfold-nonclosed-arcs
DATA = {
    0: ([1, 1, -1, 1, 0, -1, 0, 1, -2, 0, -1, 1], 5, [-1, -2], 3, 3),
    2: ([-1, -1, -1, -1, -1, -1, 1, -1, 0, 1, 1, 0], 10, [-1, 0], 6, 3),
    5: ([0, -1, 1, -1, -1, 0, 0, 0, 1, -1, 0, 1], 1, [0, 0], 4, 5),
    7: ([0, 0, 1, -1, 1, 1, 0, -1, 1, 0], 1, [], 10, 6),
    9: ([-1, 1, 0, 1, -1, -1, -1, 0, 1, 1], 1, [], 6, 10),
    10: ([-1, -2, 2, 0, -2, 2, 2, -1, -3, 1], 1, [], 3, 4),
}
I20 = [89, 99, 115, 160, 166, 173, 178, 190, 211, 225, 233, 261]
I13 = [97, 159, 164, 177, 210, 215, 224, 232, 250, 255]


def pfaffian(n):
    a, d, c, _, _ = DATA[n]
    p = point(n)
    for j, i in zip(I13 if n >= 7 else I20, a):
        p = badd(p, B[j], i)
    p = [{m: d * v for m, v in q.items()} for q in p]
    for j, i in zip([213, 248], c):
        p = badd(p, B[j], i)

    def recur(indices):
        if not indices:
            return {Z: 1}
        out = {}
        for i in range(1, len(indices)):
            a = entry(p, indices[0], indices[i])
            b = recur(indices[1:i] + indices[i + 1:])
            out = add(out, mul(a, b), (-1) ** (i + 1))
        return out

    return recur(list(range(6)))


x, y = S.symbols("x y")
U = (2, 3, 1, -5, 4)
V = (-3, -5, 2, -2, 3)
W = (2, 1, 1, 1, 4)
T = (3, -2, 7, 4, -2)


def frame(a, b, c, t=0):
    return tuple(x0 + c * x1 + t * x2 for x0, x1, x2 in zip(a, b, T))


def cut(f, alpha, expected):
    if alpha:
        u, v = U, frame(V, W, x, y)
    else:
        u, v = frame(U, W, x), frame(V, W, y)

    def pl(i, j):
        return S.expand(u[i] * v[j] - u[j] * v[i])

    # On the 01 chart F(pl) = H(pl) / p01^(h-5). Divide exactly before
    # reducing modulo any ideal, since a singular point may have p01=0.
    indices = [t for k in (2, 3, 4) for t in ((k, 1), (0, k))] + [(0, 1)]
    a = [S.Poly(pl(i, j), x, y, domain=S.QQ) for i, j in indices]
    h = max(map(sum, f))
    assert h > 5
    powers = [[b**i for i in range(h + 1)] for b in a]
    H = S.Poly(0, x, y, domain=S.QQ)
    grad = [H] * 7
    for m, c in f.items():
        exps = m + (h - sum(m),)
        H += c * S.prod(powers[i][r] for i, r in enumerate(exps) if r)
        for k, j in enumerate(exps):
            if j:
                grad[k] += c * j * S.prod(
                    powers[i][r - (i == k)] for i, r in enumerate(exps)
                    if r - (i == k)
                )
    G = H.exquo(a[-1]**(h - 5))
    g = G.as_expr()
    assert G.total_degree() == 5
    top = sum(c * x**i * y**j for (i, j), c in G.terms() if i + j == 5)
    assert S.gcd(top.diff(x), top.diff(y)).is_constant()
    I = S.groebner([g, g.diff(x), g.diff(y)], x, y, order="lex", domain=S.QQ)
    assert len(I.polys) == 2 and I[0].diff(x) == 1 and not I[1].has(x)
    d = S.Poly(I[1], y, domain=S.QQ)
    assert d.is_sqf and d.degree() == expected

    def mod(e):
        return S.Poly(e.subs(x, x - I[0]), y, domain=S.QQ).rem(d)

    hessian = mod(g.diff(x, 2)*g.diff(y, 2) - g.diff(x, y)**2)
    assert hessian.gcd(d).degree() == 0

    # Differentiate the quotient under all matrix units acting on the frame.
    grad[-1] -= (h - 5) * a[-1]**(h - 6) * G
    for i in range(5):
        for j in range(5):
            H1 = sum(
                s * (pl(j, b) if i == c else pl(c, j) if i == b else 0)
                for s, (c, b) in zip(grad, indices)
            )
            G1 = H1.exquo(a[-1]**(h - 5))
            assert not mod(G1.as_expr())


if __name__ == "__main__":
    for n, (*_, a, b) in DATA.items():
        f = pfaffian(n)
        cut(f, True, a)
        cut(f, False, b)
        print(f"L{n}: a={a} b={b}", flush=True)


    # Z_C for the nodal quintic corresponding to L2.
    z = S.symbols("z:6")
    t = S.Symbol("t")
    F = S.Poly.from_dict(pfaffian(2), *z).as_expr()
    H = F.subs({
        z[0]: -1 / (10*t) - t*z[1],
        z[2]: -t**2 - t*z[3],
        z[4]: t**3 + 1 / (100*t**2) - t*z[5],
    })
    assert S.expand(H) == 0
    # F and all partial derivatives vanish along this incidence.
    for j in (0, 2, 4):
        H = S.diff(F, z[j]).subs({
            z[0]: -1 / (10*t) - t*z[1],
            z[2]: -t**2 - t*z[3],
            z[4]: t**3 + 1 / (100*t**2) - t*z[5],
        })
        assert S.expand(H) == 0
    print("L2 nodal quintic singular incidence verified")
