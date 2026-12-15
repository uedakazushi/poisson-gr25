#!/usr/bin/env python3
"""Transverse curves on every remaining hexagon-axis locus for Gr(2,5)."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as S

import polyvectors as P
import verify_sixfold_hexagon_axes as axes
from verify_sixfold_t2_pair import br, combo
from verify_sixfold_one_root_axes import scale

HERE = Path(__file__).resolve().parent
DEST = (HERE.parent / "certificates" if HERE.name == "scripts" else HERE) / "sixfold_hexagon_transverse.json"
PRIME = 65521

# Keys are row indices in sixfold_hexagon_axes.json. The tuples give
# (S-degree, indices, coefficients). Degree zero uses the axis-fixed basis,
# while all other degrees use the exterior products in polyvectors.B.
CURVES = {
    11: (-5, [143, 123], '-x37,-5*x29'),
    12: (-5, [143, 123], '-x37,-5*x29-2*x31'),
    14: (-5, [143, 123], '-x37,-x27-2*x29'),
    16: (-4, [147, 106], '-x36,x27+x29'),
    25: (-5, [143, 123], '-x15,x12'),
    29: (-4, [147, 106], '-x36,4*x29+x30'),
    30: (-4, [147, 106], 'x37,4*x29+x31'),
    31: (-4, [147, 106], '-x37,x28'),
    38: (-3, [185, 52, 10, 1], '3*x23*(x22+x23),3*x23*x35,-3*x23*x28,2*x28*x35'),
    43: (0, [34, 30, 3, 0, 1, 4, 2, 5], '5*x28*x35,5*x28*x31,-2*x23*x31,3*x23*x31,-4*x23*x31,x23*x31,-x23*x31,-2*x23*x31'),
    44: (0, [11, 1, 0, 2, 10, 5, 4, 9, 3, 7, 6, 8], '-5*(x21-2*x23),-3*x21-2*x23,3*x21,-9*x21+16*x23,-5*(x21-2*x23),-x21-2*x23,3*x21-4*x23,-5*(x21-2*x23),-x21-2*x23,5*(x21-2*x23),5*(x21-2*x23),5*(x21-2*x23)'),
    57: (-3, [185, 71], 'x42+x43,-x27'),
    72: (-3, [71, 10, 52, 1], '-(x22+x23+x25)*(2*x22-x23+2*x25),-x25*(2*x22-x23+2*x25),x35*x39,x35*(2*x22-x23+2*x25)'),
    73: (-3, [71, 1, 10, 52], '-9*x23**2,3*x23*x35,-3*x23*x25,3*x12*x23+x35*x39'),
    76: (-1, [194, 158], '-x35,x22-x23+x25'),
    77: (-3, [71, 1, 52], '(x21+x23)*(x21+x22-x23),(x34-x35)*(x21+x22-x23),-x12*x21-x12*x23+x34*x39-x35*x39'),
    80: (-2, [207, 36, 141, 206, 51, 76, 0, 189, 70, 14], '2*x23*x27,2*x27*x31,-6*x23*x27,4*x23*x27,10*x23*x28,-2*x27*x31,-10*x28*x31,-4*x23*x27,4*x23*x27,10*x27*x28'),
    81: (-2, [207, 36, 141, 206, 76, 189, 70], 'x23,x31,-x22-x23,x22,-x31,-x22,x22'),
    87: (-1, [158, 8], 'x43,-x28'),
    100: (-1, [158, 8], 'x43,-x28'),
    101: (-4, [143, 53, 72, 2, 24], '-2*x43**2,x23*x43,-2*x23*x43,-x23*x27,-x13*x23'),
    102: (-3, [71, 1, 10, 52], '9*x23**2-6*x23*x24-9*x23*x25+x24**2+2*x25**2+3*x28*x39,x34*(3*x23-x24-2*x25),3*x23*x24-x24**2-x28*x39,-3*x12*x23+2*x12*x25+x34*x39'),
    103: (-3, [71, 1, 10, 52], '3*x22*x23+3*x23**2-9*x23*x25+4*x25**2+2*x28*x39,x34*(x22+x23-x25),x25*(3*x23-2*x25),-3*x12*x23+2*x12*x25+x34*x39'),
    104: (-3, [71, 1, 10, 52], '-27*x23**3-36*x23**2*x24-27*x23**2*x25-15*x23*x24**2-6*x23*x25**2-21*x23*x28*x39-2*x24**3-4*x24*x28*x39-2*x25*x28*x39,-3*(3*x23**2*x34-3*x23**2*x35-x23*x25*x34-5*x23*x25*x35-2*x28*x35*x39),-9*x23**2*x24-9*x23*x24**2-9*x23*x28*x39-2*x24**3-4*x24*x28*x39-2*x25*x28*x39,9*x12*x23**2+9*x12*x23*x24+2*x12*x24**2-6*x23*x34*x39+3*x23*x35*x39+2*x25*x34*x39+2*x25*x35*x39'),
    105: (-3, [71, 10, 52, 1], '-3*x22*x23-3*x23**2-15*x23*x25-8*x25**2+4*x28*x39,-x25*(3*x23+4*x25),x35*x39,x35*(x22+x23+3*x25)'),
    106: (-3, [185, 71], 'x42,-x27'),
    107: (-3, [185, 71], 'x42+x43,-x27'),
    108: (-1, [158, 8], 'x43,-x28'),
    110: (-3, [185, 71], 'x42+x43,-x27'),
    111: (-3, [185, 71], 'x43,-x27'),
}
CORRECTIONS = {
    80: ([143, 53, 24, 77, 2],
         '-20*x23*x27**2,20*x23*x27*x28,20*x27*x28*x31,25*x27**2*x28,25*x27*x28**2'),
    81: ([143], '-2*x22-x23'),
}


def weight(n, k):
    axis = axes.flats.lines[n-1]["axis"]
    return sum(axis[P.labels[u][0]] - axis[P.labels[u][1]] for u in P.gpairs[k])


def verify_brackets(blocks, equations, variables):
    gb = S.groebner(equations, *variables, order="grevlex", domain="QQ")
    counts = []
    for d in range(1, 2*len(blocks)-1):
        out = {}
        for j, k in combinations_with_replacement(range(len(blocks)), 2):
            if j+k != d:
                continue
            for v, p in blocks[j]:
                for w, q in blocks[k]:
                    out = P.add(out, br(p, q), v*w*(1 if j == k else 2))
        residual = {S.expand(c) for c in out.values()} - {S.Integer(0)}
        for c in residual:
            assert gb.reduce(c)[1] == 0
        counts.append(len(residual))
    return counts


def evaluate(block, sub):
    vals = [w.xreplace(sub) for w, _ in block]
    assert all(v.is_Integer for v in vals)
    return combo([int(v) for v in vals], [q for _, q in block])


def check(i, row, witnesses):
    n = row["n"]
    fixed = axes.space(n)[0]
    variables = [axes.X[j] for j in row["indices"]]
    fields = [fixed[j] for j in row["indices"]]
    equations = axes.polys(row["ideal"])
    blocks = [list(zip(variables, fields))]
    sub = dict(zip(variables, map(S.Integer, row["sample"])))
    assert not any(g.xreplace(sub) for g in equations)
    m, indices, coef = CURVES[i]
    info = []
    specs = [(indices, coef)]
    if i in CORRECTIONS:
        specs.append(CORRECTIONS[i])
    for power, (ids, text) in enumerate(specs, 1):
        linear = axes.polys(text)
        assert len(linear) == len(ids)
        assert all(x.free_symbols <= set(variables) for x in linear)
        if m:
            assert all(weight(n, k) == m*power for k in ids)
        blocks.append([(v, (P.B if m else fixed)[j]) for j, v in zip(ids, linear)])
        info.append(dict(indices=ids, coefficients=text))
    counts = verify_brackets(blocks, equations, variables)
    p, tangent, *extra = [evaluate(b, sub) for b in blocks]
    assert not br(p, p)
    matrix = S.Matrix(equations).jacobian(variables).xreplace(sub)
    dirs = [combo(scale(c), fields) for c in matrix.nullspace()]
    assert len(dirs) == row["dimension"]
    orbit = [P.lie_derivative(v, p) for v in P.vectors]
    columns = [P.sparse_column(g) for g in orbit + dirs]
    r0 = P.rank_columns(columns, p=PRIME)
    r1 = P.rank_columns(columns+[P.sparse_column(tangent)], p=PRIME)
    assert r0 == row["dimension"]+19 and r1 == r0+1
    print(i, m, r0, r1, counts, flush=True)
    extra0 = dict(component=component(i, blocks, sub, witnesses)) if i in [80, 81] else {}
    return dict(**extra0, axis=n, degree=m, blocks=info, reduced=counts, ranks=[r0, r1])


def old_point():
    """The r of thm:sixfold-one-root-open."""
    import verify_sixfold_one_root_transverse as old
    chart = json.loads(old.axes.DEST.read_text())["axes"]["11"]["charts"][0]
    p = combo(chart["pieces"]["18"]["sample"], [old.basis(11)[j] for j in chart["indices"]])
    sub = dict(zip(old.variables, [104, 38, 86, 144]))
    for ids, coefs in (old.DIRECTIONS[18], old.SECOND[18]):
        p = P.badd(p, combo([int(w.subs(sub)) for w in coefs], [P.B[j] for j in ids]))
    return p


def shear(p, i, j, c):
    """Push forward along 1+cE_ij, using the anti-homomorphic fields."""
    d = p
    for r in range(1, 6):
        d = [{m: x*S.Rational(-c, r) for m, x in f.items()}
             for f in P.lie_derivative(P.vf(i, j), d)]
        if not any(d):
            return p
        p = P.badd(p, d)
    raise AssertionError("exponential did not terminate")


def split(p, h):
    weights = [h[i]-h[j] for i in range(2, 5) for j in range(2)]
    out = {}
    for k, (a, b) in enumerate(P.pairs):
        for u, c in p[k].items():
            degree = weights[a]+weights[b]-sum(w*d for w, d in zip(weights, u))
            out.setdefault(degree, [{} for _ in P.pairs])[k][u] = c
    return out


def normal_test(p, old=False):
    if old:
        p = shear(p, 2, 4, 6)
        p = shear(shear(shear(p, 1, 2, 1), 2, 1, -1), 1, 2, 1)
    else:
        p = shear(p, 1, 4, 44)
    assert not any(P.lie_derivative(P.vf(2, 1), p))
    h = (1, -1, 1, 1, 0)
    pieces = split(p, h)
    assert min(pieces) == 1
    generates = [any(P.lie_derivative(P.vf(i, j), pieces[1])) for i, j in [(0, 3), (3, 0)]]
    assert any(generates) == old
    return dict(minimal_weight=1, sl2_nonzero=generates)


def component(i, blocks, sub, witnesses):
    p, d, z = [evaluate(b, sub) for b in blocks]
    t = 1
    r = P.badd(P.badd(p, d, t), z, t*t)
    assert not br(r, r)
    orbit = [P.sparse_column(P.lie_derivative(v, r)) for v in P.vectors]

    jac = P.rank_columns([br(r, f) for f in P.B], p=PRIME)
    assert jac == 228
    c = 44 if i == 80 else 1
    scale0 = 10404 if i == 80 else 8
    x0, x1, x4, x5 = [P.variable(j) for j in (0, 1, 4, 5)]
    form = P.add(x0, P.add(P.mul(x0, x5), P.mul(x1, x4), -1), c)
    pf = {P.Z: scale0}
    for a in [x4, x4, form, form, form]:
        pf = P.mul(pf, a)
    assert P.bivector_pfaffian(r) == pf
    assert P.rank_columns(orbit, p=PRIME) == 23
    assert not P.add(orbit[P.labels.index((2, 1))], orbit[P.labels.index((2, 4))], c)
    scaled = P.rank_columns(orbit+[P.sparse_column(r)], p=PRIME)
    assert scaled == (24 if i == 80 else 23)
    if i == 81:
        # All terms in all curves in row 81, even before imposing the equations.
        for b in blocks:
            for _, g in b:
                assert set(split(g, (3, 0, 2, 1, 0))) == {2}
        direction = [(v.diff(axes.X[20])+v.diff(axes.X[22]), f) for b in blocks for v, f in b]
        variation = evaluate(direction, sub)
        assert not P.add(P.sparse_column(P.lie_derivative(P.vf(2, 1), variation)),
                         P.sparse_column(P.lie_derivative(P.vf(2, 4), variation)))
        assert P.rank_columns(orbit+[P.sparse_column(variation)], p=PRIME) == 24
    info = dict(parameter=t, orbit=23, scaled=scaled, jacobian=jac,
                stabilizer_unit=[2, 1, c], pfaffian=[scale0, c])
    if i == 81:
        info["line"] = line81(r, variation, witnesses)
    if i == 80:
        witnesses["open"] = shear(r, 1, 4, 44)
        info["group"] = group80(r)
        info["normal"] = normal_test(r)
        info["old"] = normal_test(old_point(), True)
    return info



def characters(q):
    fields = {(): q}
    for j in range(5):
        fields = {key+(m,): v for key, f in fields.items()
                  for m, v in split(f, [int(i == j) for i in range(5)]).items()}
    return fields


def line81(r, variation, witnesses):
    # rho(t) = u0 + t*u1, r before shear corresponds to t=2.
    u0 = shear(P.badd(r, variation, -2), 1, 4, 1)
    u1 = shear(variation, 1, 4, 1)
    for u in [u0, u1]:
        assert not any(P.lie_derivative(P.vf(2, 1), u))
    for t in [0, 1, 2, 3]:
        assert P.bivector_pfaffian(P.badd(u0, u1, t)) == (
            {(3, 0, 0, 0, 2, 0): 4*t} if t else {})
    l = (0, 0, 1, 0, -1)
    k = (0, -1, 1, 0, 0)
    m = (1, -1, -1, 1, 0)
    n = (0, -1, 0, 2, -1)
    f, g = characters(u0), characters(u1)
    assert set(f) == {l, k, m, n} and set(g) == {l, k}
    assert not any(P.badd(f[l], g[l], S.Rational(21, 2)))
    assert P.rank_columns([P.sparse_column(h) for h in [f[k], g[k]]], p=PRIME) == 2

    def deriv(b):
        return P.lie_derivative(P.vf(4, 1), b)
    assert not any(P.badd(deriv(f[l]), f[k]))
    c = deriv(f[k])
    assert any(c) and set(characters(c)) == {(0, -2, 1, 0, 1)}
    for b in [c, g[k], f[m], f[n]]:
        assert not any(deriv(b))

    # Exact Lie ranks by homogeneous blocks throughout the line.
    h = (3, 0, 2, 1, 0)
    t = S.Symbol("t")
    q = P.badd(u0, u1, t)
    table = []
    for d in range(-3, 4):
        cols = [P.sparse_column(P.lie_derivative(P.vectors[i], q))
                for i, (a, b) in enumerate(P.labels)
                if h[a]-h[b] == d and (a, b) != (2, 1)]
        keys = sorted(set().union(*cols))
        mat = S.Matrix([[v.get(w, 0) for v in cols] for w in keys])
        rows = mat.T.subs(t, 2).rref()[1]
        assert len(rows) == len(cols)
        minor = S.factor(mat[list(rows), :].det())
        special = []
        for factor, _ in S.factor_list(minor)[1]:
            assert S.degree(factor, t) == 1
            a, = S.solve(factor, t)
            rank = mat.subs(t, a).rank()
            wanted = int((d == 0 and 2*a == 21) or (d == 3 and a*a == 441))
            assert len(cols)-rank == wanted
            special.append([str(a), rank])
        table.append(dict(degree=d, size=len(cols), minor=str(minor), roots=special))
    assert set(split(P.badd(u0, u1, S.Rational(21, 2)), (-1, 0, 0, 1, 2))) == {0}
    old = shear(shear(shear(shear(old_point(), 2, 4, 6), 1, 2, 1), 2, 1, -1), 1, 2, 1)
    witnesses["line"] = (u0, u1, old)
    return dict(weights=[l, k, m, n], pfaffian="4*t*z0**3*z4**2", lie=table)



def group80(r):
    v = shear(shear(r, 1, 4, 44), 0, 3, -95)
    pieces = split(v, (1, -1, 1, 1, 0))
    assert set(pieces) == {1, 2, 3, 4}
    l, m, z, w = [characters(pieces[i]) for i in range(1, 5)]
    assert set(l) == {(0, 0, 1, 0, -1)}
    assert set(m) == {(0, -1, 1, 0, 0), (1, 0, 0, 1, -2), (1, -1, -1, 1, 0)}
    assert set(z) == {(1, -1, 0, 1, -1), (0, -1, 0, 2, -1)}
    assert set(w) == {(1, -2, 0, 1, 0)}
    def action(i, j, f):
        return P.lie_derivative(P.vf(i, j), f)
    k = m[(0, -1, 1, 0, 0)]
    y = action(3, 0, action(0, 3, k))
    assert any(y)
    scalar2 = P.badd(P.badd(k, k), y, -1)
    shift = action(4, 1, pieces[1])
    assert P.rank_columns([P.sparse_column(x) for x in [scalar2, shift]], p=PRIME) == 2
    for i, j in [(0, 3), (3, 0)]:
        for f in [pieces[1], shift, scalar2]:
            assert not any(action(i, j, f))
        assert not any(action(i, j, action(i, j, k)))
    for i in (0, 3):
        assert not any(action(i, 4, pieces[1]))
        for p in [action(i, 4, pieces[2]), action(i, 1, pieces[1])]:
            assert all(wt[2] == 1 for wt in characters(p))
    return dict(shear=-95, support=[sorted(f) for f in [l, m, z, w]])



def lift_test(open_point, u0, u1, old):
    from verify_sixfold_one_lifts import br as yang_baxter
    # Lift five times each point to the ordered exterior basis.
    coeffs = [
        {70: 9504, 2: 992750, 0: -16150, 189: -9504, 77: 413820, 181: 126,
         51: 17100, 75: -4180, 34: 85, 209: 2376, 207: 2376, 141: -2376,
         206: 2376, 183: 36, 14: 16720, 13: -85, 182: 36, 12: 95, 184: -54, 222: 110},
        {70: -84, 189: 84, 34: 10, 209: -21, 207: -21, 141: 21, 206: -21,
         183: -84, 13: -10, 182: 126, 184: 21, 181: 21, 222: 35},
        {70: 8, 189: -8, 209: 2, 207: 2, 141: -2, 206: 2, 183: 3, 181: 3, 184: -2, 182: -2},
        {70: -2064, 189: 2064, 77: 3040, 181: -344, 75: 760, 34: 520, 209: -516,
         207: -516, 141: 516, 206: -516, 183: -129, 14: 760, 13: -520, 182: -129,
         12: 190, 184: 86, 212: 720}]
    def linear(c):
        q = [{} for _ in P.pairs]
        for i, v in c.items():
            q = P.badd(q, P.B[i], v)
        return q
    def dual_unit(i, j):
        coord = [{P.Z: 1}]+[P.variable(a) for a in range(4)]
        return [P.add(coord[i] if j == k else {}, P.mul(coord[i], coord[k]) if j == 0 else {}, -1)
                for k in range(1, 5)]+[{}, {}]
    def field(i, j):
        unit = dual_unit(i, j)
        if i != j:
            return unit
        return [P.add(a, b, -1) for a, b in zip(unit, dual_unit(4, 4))]
    fields = [field(*pair) for pair in P.labels]
    dual = []
    for q, c in zip([open_point, u0, u1, old], coeffs):
        assert not any(P.badd(linear(c), q, -5))
        v = [{} for _ in P.pairs]
        for k, w in c.items():
            i, j = P.gpairs[k]
            v = P.badd(v, P.wedge(fields[i], fields[j]), w)
        dual.append(v)
    a, t = S.symbols("a t")
    v = P.badd(dual[1], dual[2], a)
    obs = [P.sparse_column(P.linearized(q, q)) for q in [dual[0], v, dual[3]]]
    assert obs[0] and obs[2]
    polys = [S.Poly(c, a) for c in obs[1].values()]
    assert S.Poly(S.gcd_list([p.as_expr() for p in polys]), a).monic().as_expr() == a-S.Rational(21, 2)

    def degree(i, h):
        return sum(h[P.labels[k][0]]-h[P.labels[k][1]] for k in P.gpairs[i])
    ids = [i for i in range(276) if degree(i, (3, 0, 2, 1, 0)) == 2
           and degree(i, (-1, 0, 0, 1, 2)) == 0]
    A = {7: -t, 13: -2, 34: 2, 181: S.Rational(21, 2), 182: t+21,
         183: -t-S.Rational(21, 2), 187: t, 203: t, 222: 7}
    assert A.keys() <= set(ids)
    assert P.rank_columns([P.sparse_column(P.B[i]) for i in ids], p=PRIME) == len(ids)-1
    assert not any(P.badd(linear(A), P.badd(u0, u1, S.Rational(21, 2)), -1))
    eqs = set(S.factor(c) for c in yang_baxter(A, A).values())
    assert eqs == {4*t, -4*t, t*(2*t+63), -t*(2*t+63)}
    return dict(coefficients_times_five=coeffs, dual_counts=list(map(len, obs)), special=ids,
                lift={k:str(c) for k, c in A.items()})


def certificate():
    assert S.isprime(PRIME)
    data = json.loads(axes.DEST.read_text())["pieces"]
    remaining = {int(i) for i, row in data.items() if not row.get("line") and "contained" not in row}
    assert remaining == set(CURVES)
    witnesses = {}
    curves = {i: check(i, data[str(i)], witnesses) for i in sorted(remaining)}
    curves[81]["component"]["line"]["lifts"] = lift_test(witnesses["open"], *witnesses["line"])
    return dict(prime=PRIME, curves=curves)


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(certificate(), indent=2, sort_keys=True) + "\n"
    if args.write:
        DEST.write_text(result)
    assert DEST.read_text() == result
    print("Verified transverse Poisson curves for all thirty remaining hexagon-axis loci.")
