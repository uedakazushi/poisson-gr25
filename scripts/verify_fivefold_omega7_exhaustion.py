#!/usr/bin/env python3
"""Exhaustion over the open orbit of Omega_7, using exact arithmetic.

Recover the tensor at q0 through weight four. Keep only necessary equations
through weight three. Check a seven-set cover over Q, a transverse Poisson
line on K1 and translations to known q_* graphs on K2, K3 and K4.
"""

from argparse import ArgumentParser
import json
from verify_fivefold_qstar_pf_bound import run_singular, charts
import flint

import verify_fivefold_qstar_positive as Q
from verify_fivefold_qstar_omega18 import pfaffian

P, V, F, L = Q.P, Q.V, Q.F, Q.L
CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega7_exhaustion.json")
ctx = flint.fmpq_mpoly_ctx.get(Q.NAMES)
X = list(ctx.gens())
Z = ctx.constant(0)
q0 = {125: F(1), 103: F(-1), 122: F(1)}
E, weights, _, lie = Q.C.C.chart_model()
Q0 = V.combine(q0, E)


def digest(coeff):
    return Q.digest_polynomials(coeff.get(i, Z) for i in range(126))


def basis():
    assert not P.sparse_column(P.linearized(Q0, Q0))
    assert {(i, j): P.entry(Q0, i, j) for i, j in P.pairs if P.entry(Q0, i, j)} == {
        (0, 2): {P.Z: 1},
        (0, 3): {P.Z: 1},
        (3, 4): {P.Z: 1},
    }
    # In chart_model fields 5,6,7 come from the transposes of roots 1,2,3.
    # They span the symmetric lower block. Any product of two vanishes.
    blocks = [
        {(j, i): c for (i, j), c in root.items()}
        for root in Q.C.C.V.POSITIVE_ROOTS[1:4]
    ]
    assert blocks == [{(4, 1): 1}, {(4, 0): 1, (3, 1): 1}, {(3, 0): 1}]
    assert all(j != k for A in blocks for B in blocks for i, j in A for k, l in B)
    assert lie[3] == [{P.Z: 1}, {}, {}, {}, {}, {}] and lie[10] == [
        {},
        {},
        {},
        {P.Z: 1},
        {},
        {},
    ]
    by_weight = [[], []]
    D = L.Span()
    D0 = L.Span()
    for i, v in enumerate(E):
        D.add(P.sparse_column(P.linearized(Q0, v)), i)
        D0.add(P.sparse_column(v), i)
    O = L.Span()
    for i, v in enumerate(lie):
        rem, b = D0.solve(P.sparse_column(P.lie_derivative(v, Q0)))
        assert not rem
        assert O.add(b, i)[0] == (i not in (1, 2, 3, 10, 11))
        if i in (1, 2, 3, 10, 11):
            assert not b
            continue
        w = int(i in (5, 6, 7))
        assert all(weights[j] == w for j in b)
        assert all(sum(m) == w + 1 for entry in v for m in entry)
        by_weight[w].append(i)
    assert by_weight == [[0, 4, 8, 9, 12, 13, 14], [5, 6, 7]]
    normal = [b for i, b in enumerate(D.relations) if O.add(b, 15 + i)[0]]
    N = {w: [b for b in normal if all(weights[j] == w for j in b)] for w in range(5)}
    assert [len(N[w]) for w in N] == [3, 22, 5, 0, 0]
    assert len(D) == 86 and len(O) == 40
    return (
        D,
        N[1] + N[2],
        dict(
            jacobian_rank=len(D),
            orbit_fields=by_weight,
            normal_dimensions=[len(N[w]) for w in N],
        ),
    )


def correction(D, co, w):
    """Subtract the D-lift using polynomial coefficients and return the residual."""
    parts = {
        j: V.combine({i: v for i, v in co.items() if weights[i] == j and v}, E)
        for j in range(1, w)
    }
    vector = {}
    for j in range(1, w // 2 + 1):
        col = P.sparse_column(P.linearized(parts[j], parts[w - j]))
        L.accumulate(vector, col, F(1, 2) if j + j == w else F(1))
    lift = {}
    for row, (old, ol) in sorted(D.pivots.items()):
        a = vector.get(row, 0)
        if a:
            L.accumulate(vector, old, -a)
            L.accumulate(lift, ol, a)
    assert all(weights[i] == w for i in lift)
    L.accumulate(co, lift, -1)
    return [vector[k] for k in sorted(vector)]


def det(q, order):
    A, B, C, D, E4, F4, G, H, I = [
        P.entry(q, i, j)
        for i, j in (
            (0, 1),
            (0, 2),
            (1, 2),
            (0, 3),
            (0, 4),
            (1, 3),
            (1, 4),
            (2, 3),
            (2, 4),
        )
    ]
    add = P.add

    def mul(a, b):
        out = {}
        for i, p in a.items():
            for j, r in b.items():
                if sum(i) + sum(j) > order:
                    continue
                k = tuple(t + u for t, u in zip(i, j))
                out[k] = out.get(k, 0) + p * r
        return out

    X0 = add(mul(I, add(E4, F4)), mul(G, add(H, G)), -1)
    Y0 = add(mul(B, G), mul(C, add(E4, F4)), -1)
    Z0 = add(mul(C, add(H, G)), mul(B, I), -1)
    return add(add(mul(A, X0), mul(F4, Y0)), mul(D, Z0))


def model():
    D, N, data = basis()
    co = {i: ctx.constant(q0.get(i, F(0))) for i in range(126)}
    for x, row in zip(X[:27], N, strict=True):
        L.accumulate(co, row, x)
    rems = []
    stages = []
    names = [0, 1, 3, 8, 11, 15, 16, 17, 18, 19, 20]
    v = X.copy()
    for w in (1, 2, 3, 4):
        residual = correction(D, co, w)
        if w < 4:
            rems.extend(residual)
        if w == 4:
            break
        q = V.combine(co, E)
        for d in (pfaffian(q, 0, 1, 2, 3), pfaffian(q, 0, 1, 2, 4), det(q, w)):
            rems.extend(p for k, p in sorted(d.items()) if p and sum(k) == w)
        for j in (
            [j for j in range(22) if j not in names]
            if w == 1
            else range(22, 27) if w == 2 else []
        ):
            p = min(
                (p for p in rems if p.derivative(j) and p.derivative(j).is_constant()),
                key=lambda p: (len(p), str(p)),
            )
            sub = X.copy()
            sub[j] = X[j] - p / p.derivative(j).leading_coefficient()
            rems = [p.compose(*sub) for p in rems if p]
            v = [p.compose(*sub) for p in v]
            co = {i: p.compose(*sub) for i, p in co.items() if p}
        rems = [p for p in rems if p]
        stages.append(
            dict(weight=w, jacobi_rows=len(residual), cumulative_rows=len(rems))
        )
    assert tuple(i for i in range(27) if v[i] == X[i]) == tuple(names)
    assert len(rems) == 188 and sum(map(len, rems)) == 3390
    assert all(p.compose(*v) == p for p in co.values())
    data.update(
        variables=[str(X[j]) for j in names],
        substitution=list(map(str, v[:27])),
        stages=stages,
        equations=len(rems),
        equations_sha256=Q.digest_polynomials(rems),
        restoration_sha256=digest(co),
    )
    return names, co, rems, data


a, u, b, d, h, e, r, l, q, s, t = [
    X[j] for j in (0, 1, 3, 8, 11, 15, 16, 17, 18, 19, 20)
]
K = [
    [t, q, l, r, h - e, b, u - e, 2 * a + d],
    [t, s, q, l, h - e, b],
    [2 * s - t, q, r, h - e, b, u + e, d * l + 2 * e * t],
    [
        q,
        r,
        h - e,
        b,
        2 * a + d,
        u * s - e * s + e * t,
        e * l - s * t,
        d * l + 2 * e * t,
        u * l - s * t + t * t,
        2 * e * e + d * s,
        2 * u * e + d * s - d * t,
    ],
    [
        h - e,
        b - d,
        u - e,
        r * q - e * t,
        2 * a * q + d * q + 4 * r * t + t * t,
        2 * a * e + d * e + 4 * r * r + r * t,
    ],
    [r, e, h, b - d, u],
    [s - t, h - e, b - d, u - e, r * q - e * t],
]


def verify_sing(names, eq):
    polys = lambda f: ",".join(map(str, f))
    txt = f'ring R=0,({polys(X[i] for i in names)}),dp;option(redSB);ideal G=std(ideal({polys(eq)}));"ideal",size(G),dim(G);\n'
    for i, k in enumerate(K, 1):
        txt += f'ideal K{i}=std(ideal({polys(k)}));"K",{i},dim(K{i}),size(reduce(G,K{i}));\n'
    txt += "ideal J=K1;\n"
    for i in range(2, 8):
        txt += f'J=std(intersect(J,K{i}));"J",{i},size(J);\n'
    txt += """
"saturated",size(reduce(quotient(K4,ideal(x17)),K4)),size(reduce(quotient(K5,ideal(x18)),K5)),size(reduce(quotient(K7,ideal(x18)),K7));
ideal H; int errors; int j; int i;
for(i=1;i<=3;i++){
 H=std(quotient(G,J)); errors=0;
 for(j=1;j<=size(J);j++){errors=errors+size(reduce(H*J[j],G));}
 "res",i,size(H),dim(H),errors;
 G=H;
}
"END";
quit;
"""
    lines = run_singular(txt)
    expected = ["ideal 94 6"]
    expected += [f"K {i} {dim} 0" for i, dim in enumerate((3, 5, 4, 3, 6, 6, 6), 1)]
    expected += [f"J {i} {n}" for i, n in enumerate((8, 13, 14, 34, 30, 25), 2)]
    expected += [
        "saturated 0 0 0",
        "res 1 78 4 0",
        "res 2 12 3 0",
        "res 3 1 -1 0",
        "END",
    ]
    assert lines == [line.split() for line in expected], lines[:30]
    return dict(
        candidates={f"K{i}": list(map(str, gen)) for i, gen in enumerate(K, 1)},
        singular=lines,
    )


def qs_restore(z):
    _, _, _, D, N1, N2 = Q.local_basis()
    co = {125: ctx.constant(1), 103: ctx.constant(-1)}
    for p, row in zip(z, N1 + N2, strict=True):
        L.accumulate(co, row, p)
    for w in (2, 3, 4):
        assert not correction(D, co, w)
    return {i: p for i, p in co.items() if p}


def orbit(tensor):
    return [P.sparse_column(P.lie_derivative(field, tensor)) for field in lie] + [
        P.sparse_column(tensor)
    ]


def transverse_line(coeff):
    point = [0] * 29
    point[8] = point[19] = 1
    tensor = V.combine({i: p(*point) for i, p in coeff.items() if p(*point)}, E)
    direction = {
        112: 1,
        15: -1,
        52: -1,
        71: -1,
        46: -1,
        81: 1,
        74: 1,
        55: 1,
        37: -1,
        19: -1,
        50: -1,
    }
    w = V.combine(direction, E)
    assert not P.sparse_column(P.linearized(tensor, w))
    assert not P.sparse_column(P.linearized(w, w))
    span = orbit(tensor)
    ranks = [L.rank(span), L.rank(span + [P.sparse_column(w)])]
    assert ranks == [13, 14]
    return dict(
        point_d_e_s=[1, 0, 1],
        line_direction=sorted([j, c] for j, c in direction.items()),
        ranks=ranks,
    )


def translate(i, v, coeff, tensor):
    # Recover the q_* graph before the simultaneous u,e shift in K2.
    z = [Z] * 29
    for j in (0, 1, 3, 15, 16, 17, 18, 19, 20):
        z[j] = v[j]
    z[9] = v[8]
    z[2] = z[4] = -v[16]
    z[11] = v[15]
    z[12] = 2 * v[16]
    z[27] = (
        -4 * z[0] * z[19]
        + 2 * z[0] * z[20]
        + z[3] * z[19]
        - 2 * z[9] * z[19]
        + z[9] * z[20]
        - 4 * z[16] * z[17]
    )
    graph = {2: "BOmega", 3: "Lminus", 4: "T6"}[i]
    _, fixed, sets, *_ = next(chart for chart in charts() if graph in chart[2])
    assert all(z[j] == c for j, c in fixed.items())
    assert not any(p.compose(*z) for p in sets[graph])
    ref = qs_restore(z)
    delta = {j: coeff.get(j, Z) - ref.get(j, Z) for j in range(126)}
    assert {j: p for j, p in delta.items() if p} == (
        {122: 1, 48: -4 * r} if i == 2 else {122: 1}
    )
    derivative = P.sparse_column([P.diff(p, 0 if i == 2 else 3) for p in tensor])
    if i == 2:
        # Evaluate at a_chart + 1/(u-e) and compare to ref with u,e both
        # decreased by d*r/(u-e). Both translations are affine in the shift.
        def along(p):
            return p.derivative(1) + p.derivative(15)

        assert all(not along(along(p)) for p in ref.values())
        assert all(not P.diff(P.diff(p, 0), 0) for p in tensor)
        for j, p in delta.items():
            delta[j] = (u - e) * p + d * r * along(ref.get(j, Z))
        L.accumulate(derivative, P.sparse_column(V.combine(delta, E)), 1)
        assert not derivative
    else:
        # Translation by -1/t in the fourth chart coordinate removes E122.
        assert derivative == P.sparse_column(V.combine({122: t}, E))
    return dict(
        qstar_graph=graph,
        qstar_parameters=list(map(str, z)),
        qstar_restoration_sha256=digest(ref),
    )


def verify_models(co):
    # K3 and K4 are normalized by Euler scaling to x17=1.
    rows = [
        {0: -d / 2, 1: e, 3: Z, 11: e, 16: Z, 17: Z, 18: Z, 20: Z},
        {3: Z, 11: e, 17: Z, 18: Z, 19: Z, 20: Z},
        {
            3: Z,
            11: e,
            16: Z,
            19: t / 2,
            18: Z,
            1: -e,
            8: -2 * e * t,
            17: ctx.constant(1),
        },
        {
            3: Z,
            11: s * t,
            16: Z,
            18: Z,
            1: s * t - t * t,
            0: s * t * t,
            8: -2 * s * t * t,
            15: s * t,
            17: ctx.constant(1),
        },
    ]
    data = {}
    for i, row in enumerate(rows, 1):
        v = X.copy()
        for j, p in row.items():
            v[j] = p
        assert all(not p.compose(*v) for p in K[i - 1])
        coeff = {j: p.compose(*v) for j, p in co.items()}
        tensor = V.combine(coeff, E)
        assert not P.sparse_column(P.linearized(tensor, tensor))
        item = transverse_line(coeff) if i == 1 else translate(i, v, coeff, tensor)
        item.update(
            restoration_sha256=digest(coeff),
            substitution={str(X[j]): str(p) for j, p in row.items()},
        )
        data[f"K{i}"] = item
    return data


def samples(names, co):
    data = {}
    for i, values, expected in [
        (5, [-14337, 16, 9, 9, 16, 16, 336, 18, 1, 20, 21], 14),
        (6, [1, 0, 9, 9, 0, 0, 0, 18, 1, 20, 21], 15),
    ]:
        point = [0] * 29
        for j, c in zip(names, values, strict=True):
            point[j] = c
        assert all(not p(*point) for p in K[i - 1])
        assert all(any(p(*point) for p in gen) for k, gen in enumerate(K, 1) if k != i)
        coeff = {j: p(*point) for j, p in co.items() if p(*point)}
        tensor = V.combine(coeff, E)
        assert not P.sparse_column(P.linearized(tensor, tensor))
        orbit_rank = L.rank(orbit(tensor))
        jacobi_rank = L.rank([P.sparse_column(P.linearized(tensor, v)) for v in E])
        assert (orbit_rank, jacobi_rank) == (expected, 110)
        data[f"K{i}"] = dict(
            point=values,
            orbit_rank=orbit_rank,
            jacobi_rank=jacobi_rank,
            restoration_sha256=digest(coeff),
        )
    return data


def compute():
    names, co, rems, data = model()
    data.update(verify_sing(names, rems))
    data["exclusions"] = verify_models(co)
    data["samples"] = samples(names, co)
    return data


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
    print("PASS: open Omega_7 fibre, seven sets and four exclusions over Q")
