#!/usr/bin/env python3
"""Reduced quartic test from the leading Jacobi equations and one quintic."""
import sympy as S

import verify_fourfold_quartic_classification as Q
import verify_fourfold_quartic_nonzero as N

R = S.Rational


def specialize(eqs, values):
    return [S.expand(f.xreplace(values)) for f in eqs]


def eliminate(eqs, pivots):
    for j, x, expected in pivots:
        f = eqs[j-1]
        assert S.diff(f, x) == expected and expected != 0
        value = S.cancel(-f.subs(x, 0)/expected)
        assert value.is_polynomial()
        eqs = specialize(eqs, {x: value})
        assert eqs[j-1] == 0
    return eqs


def simple(data, eqs):
    x0, x1, x2, x3, x4, x5, x6, x7 = data['x']
    c0, c1, c2 = data['c']
    y0, y1, y2, y3, y4, y5, y6, y7, y8, y9 = data['y']
    a, b, u, v, w, t = S.symbols('a b u v w t')
    fixed = {y0: 1, y1: 0, x0: 0}
    assert eqs[2].xreplace(fixed) == -x1*y2
    fixed[y2] = 0
    first = [(2, x4, -2), (1, x3, -1), (5, x7, 4), (6, x6, -5),
             (15, c2, 2), (17, c1, -1), (16, c0, 2)]
    second = [(7, y3, -3*x1), (4, y8, 5*x1), (8, y7, -2*x1), (10, y9, 3*x1)]
    eq = eliminate(specialize(eqs[:48], fixed), first)
    ratios = {x2: a*x1, x5: b*x1, y4: u, y6: v, y5: w}
    eq = eliminate(specialize(eq, ratios), second)
    h = [S.expand(f/x1 if j < 14 else f).subs(x1*x1, t) for j, f in enumerate(eq)]
    weights = {a: 1, b: 2, u: 2, v: 3, w: 4}

    def monomials(d, variables=tuple(weights)):
        if not d:
            return [S.Integer(1)]
        if d < 0 or not variables:
            return []
        x = variables[0]
        return ([x*g for g in monomials(d-weights[x], variables)]
                + monomials(d, variables[1:]))

    cols = monomials(7)
    rows = []
    for f in h:
        if not f:
            continue
        assert f.is_polynomial() and f.free_symbols <= set(weights) | {t}
        deg, = {sum(weights[x]*k for x, k in zip(weights, powers))
                for powers in S.Poly(f, *weights).monoms()}
        for g in monomials(7-deg):
            p = S.Poly(f*g, *weights)
            rows.append([p.coeff_monomial(m) for m in cols])
    M = S.Matrix(rows)
    assert M.shape == (45, 21)
    assert M[:, :3].is_zero_matrix
    assert cols[3:7] == [a**4*v, a**3*b*b, a**3*b*u, a**3*u*u]
    assert (M[:, 6]+M[:, 3]+M[:, 4]/t+M[:, 5]/2).applyfunc(S.expand).is_zero_matrix
    active = [3, 4, 5]+list(range(7, 21))
    minors = [M[r, active].det(method='domain-ge') for r in
              (list(range(17)), list(range(13))+[21, 25, 26, 27])]
    assert S.Poly(S.gcd(*minors), t).monic().as_expr() == t**4
    assert {a*b**3, a*u**3, a**3*w, a*v**2, b*b*v, u*u*v, v*w} <= set(cols[7:])
    assert S.expand(h[23].subs({a: 0, b: 0, u: 0, w: 0})+2*v**2*(t-4)) == 0
    g = specialize(h, {a: 0, v: 0})
    assert S.expand(g[21]-g[19]-R(5, 3)*(2*t-9)*w) == 0
    assert g[10].subs(w, 0).expand() == (R(3, 5)*u**2*(b-4*u)).expand()
    assert g[19].subs({u: 0, w: 0}) == 20*b**2*t
    assert g[19].subs({b: 4*u, w: 0}).expand() == (5*u**2*(24*t+1)).expand()
    assert g[23].subs({b: 4*u, w: 0}).expand() == (u**3*(16*t+1)).expand()
    g = specialize(g, {t: R(9, 2)})
    graph = S.cancel(-g[19].subs(w, 0)/g[19].coeff(w))
    assert S.diff(g[19], w) == -R(105, 2) and graph.subs(b, 2*u/3).expand() == 2*u**2
    assert S.Poly(S.gcd(g[10].subs(w, graph), g[23].subs(w, graph)), b, u
                  ).monic().as_expr() == b-2*u/3
    # Verify the three surviving graphs in *all* equations, including low degrees.
    for patch, square in [({x5: 0, y3: 0, y4: 0, y5: 0, y6: 0, y7: 0, y8: 0, y9: 0}, None),
                          ({x2: 0, x5: 0, y3: -v, y4: 0, y5: 0, y6: v, y7: 0, y8: 0,
                            y9: v*v}, 4),
                          ({x2: 0, x5: 2*x1*u/3, y3: 0, y4: u, y5: 2*u*u, y6: 0,
                            y7: 0, y8: 2*u*u, y9: 4*u**3}, R(9, 2))]:
        out = eliminate(specialize(eqs, fixed | patch), first)
        assert all(f == 0 or (square and not S.rem(f, x1**2-square, x1)) for f in out)


def redundant(data, eqs):
    """The first quadratic-coordinate row is redundant on the other five kernels."""
    x, y, c = data['x'], data['y'], data['c']
    cases = [[1, 0, 0, 0, 0, 0, 0, 0]]
    cases += [[0, 0, R(3, 4)+v, 0, -R(1, 4)+v, 0, 0, 0]
              for v in (R(-5, 4), R(-5, 8), R(1, 4), R(3, 4))]
    for values in cases:
        fixed = dict(zip(x, values))
        ker = S.Matrix(specialize(eqs[:14], fixed)).jacobian(y).nullspace()
        z = S.symbols('z0:'+str(len(ker)))
        fixed.update(zip(y, S.Matrix.hstack(*ker)*S.Matrix(z)))
        g = specialize(eqs[:49], fixed)
        gb = S.groebner(g[:48], *(z+c), order='grevlex', domain=S.QQ)
        assert gb.reduce(g[48])[1] == 0


def exception(data, eqs):
    x, y, c = data['x'], data['y'], data['c']
    fixed = dict(zip(x, [1, 0, 1, 0, 1, 0, 0, 0]))
    ker = S.Matrix(specialize(eqs[:14], fixed)).jacobian(y).nullspace()
    z = S.symbols('z0:3')
    assert len(ker) == 3 and list(ker[0]) == [-R(15, 8), 0, R(1, 2), 0, 1]+[0]*5
    fixed.update(zip(y, S.Matrix.hstack(*ker)*S.Matrix(z)))
    g = specialize(eqs[:78], fixed)
    expected = [z[1], z[2], z[0]*(z[0]-R(128, 135)), z[0]*c[0], z[0]*c[1],
                z[0]*(c[2]-R(67, 135))]
    def gb(fs):
        return S.groebner(fs, *(z+c), order='grevlex', domain=S.QQ)
    assert gb(g[:48]) == gb(expected)
    extra = specialize(g[48:], dict(zip(z+c, [R(128, 135), 0, 0, 0, 0, R(67, 135)])))
    assert extra == [R(512, 2025)*i for i in [1, 0, 0, 1, 0, 0, -2]+[0]*23]
    return extra


def quintic(data, eqs, extra):
    x, y, c = data['x'], data['y'], data['c']
    l, m, o, p, q = S.symbols('ell m o p q')
    fixed = dict(zip(x+y, [0, 0, l, 2*m, l, -2*m, 0, 0, 0, 0, o/2, -p/8,
                           o, q/4, p/2, 0, -7*q/4, 0]))
    g = specialize(eqs[:78], fixed)
    for triple in [(1, 0, 0), (0, 1, 0)]:
        assert S.Matrix(g[:48]).jacobian(c).subs(dict(zip((o, p, q), triple))).rank() == 3
    graph = [7*q/8-4*m*m/3, 2*l*m/3-7*p/8, 7*o/8-l*l/3]
    h = specialize(g, dict(zip(c, graph)))
    assert not any(h[:48]) and h[48] == (l*o*(32*l*l-27*o)/24).expand()
    assert h[49] == h[76] == 0
    pure = specialize(h[48:], {l: 1, m: 0, o: 1, p: 0, q: 0})
    assert all(a*pure[0] == b*extra[0] for a, b in zip(extra, pure))
    weights = []
    for i, bivector in enumerate(data['basis']):
        col = Q.P.sparse_column(Q.P.lie_derivative(data['fields'][6], bivector))
        rem, image = data['coordinates'].solve(col)
        assert not rem and set(image) <= {i}
        weights.append(image.get(i, 0))
    for j, row in enumerate(data['blocks'][2], 49):
        wt, = {weights[r]+weights[s] for r, s in row}
        assert abs(wt) <= 5 or j in (50, 77)
        if j == 49:
            assert wt == 5


def verify(data):
    eqs = sum((data['residual'][d] for d in (4, 3, 2, 1, 0)), [])
    simple(data, eqs)
    redundant(data, eqs)
    extra = exception(data, eqs)
    quintic(data, eqs, extra)
    N.even_chart(data | {'residual': {d: data['residual'][d] for d in (4, 3)}})
    N.multiple_root_fibers(data | {'residual': {4: eqs[:14], 3: eqs[14:48], 2: eqs[48:49]}})
    print('PASS: reduced quartic Jacobi from 48 high equations and one binary quintic; '
          'two order-17 minors with monic gcd t^4; both types of extra points detected.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    verify(Q.model())
