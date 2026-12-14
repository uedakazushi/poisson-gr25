#!/usr/bin/env python3
"""Exhaustion in dimension >=4 at P_kappa on q or z nonzero.

Use a degree-three standard basis over Q(kappa) for necessary relations.
After scaling e by kappa-1, a subset independent of kappa suffices for
dimension bounds. Check the surviving graph in all 126 Euler directions.
"""

from argparse import ArgumentParser
from itertools import combinations
import json
import flint
from verify_fivefold_omega8_model import model, Q, P, V, F, ctx, X, Z, E, pfaffian
from verify_fivefold_qstar_pf_bound import run_singular

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_polar.json")
ORDER = (0, 1, 2, 3, 8, 5, 17, 9, 20, 11, 19, 15, 16, 18, 12, 22)
a, c, d, u, v, A, B, n, t, h, s, e, f, q, z, y = [X[j] for j in ORDER]
k = X[28]


def specialize(polys, values):
    point = [Z + values.get(i, xi) for i, xi in enumerate(X)]
    return [p.compose(*point) for p in polys]


def normal(p):
    return p / p.leading_coefficient()


def strip(polys, units):
    for p in polys:
        if not p:
            continue
        for w in units:
            while not p % w:
                p = p // w
        yield normal(p)


def low_degree(eqs):
    # Only homogeneous forms of weight at most three are needed.
    names = ",".join(str(X[j]) for j in ORDER)
    weights = ",".join(["1"] * 15 + ["2"])
    body = f"ring R=(0,k),({names}),wp({weights});option(redSB);\n"
    body += "ideal I=" + ",\n".join(str(p).replace("y6", "k") for p in eqs) + ";\n"
    body += """
degBound=3;
ideal G=std(I);
degBound=0;
ideal tests=x18*x1,x18*x8,x2*x18^2,x18*(x20*x15-x16*x18);
"TESTS",size(reduce(tests,G));
for(int i=1;i<=size(G);i++){string(G[i]);}
"END";
quit;
"""
    lines = run_singular(body)
    assert lines[0] == ["TESTS", "0"] and lines[-1] == ["END"], lines[:2]
    cols = [
        flint.fmpq_mpoly("".join(words).replace("k", "y6"), ctx)
        for words in lines[1:-1]
    ]
    assert len(cols) == 63 and all(cols)
    return cols


def reduce_chart(G):
    step = specialize(G, {18: 1, 1: 0, 2: 0, 8: 0, 16: e * t})
    alpha = (
        (k - 1)
        * (n * B - 2 * t**2 + 4 * h * B + 6 * s * t + 8 * s**2 + 2 * t * z + 6 * s * z)
        - 4 * e * B
        - 8 * e * t**2
        + 8 * s * e * t
        + (7 - k) * u
        - k * A
        - B
    ) / 2
    Y = -(u**2) + n * t + 2 * n * s + h * s + z
    monic = list(strip(step, []))
    assert all(normal(p) in monic for p in (a - alpha, y - Y))
    residual = specialize(step, {0: alpha, 22: Y})
    monic = list(strip(residual, [k - 1]))
    assert all(normal(p) in monic for p in (u * (2 * n + 3), u * (n - 4)))
    # From this point on, e stands for epsilon=e_original/(k-1).
    scaled = specialize(residual, {3: 0, 15: (k - 1) * e})
    rational = [p for p in strip(scaled, [k - 1]) if not p.derivative(28)]
    assert len(rational) == 26
    assert all(normal(p) in rational for p in (n * s - h * t, e * (n * t - z)))
    return rational, alpha, Y


def chart(gens, variables, expected, tests=()):
    # The three cases below the graph are upper bounds, so no radical computation is needed.
    names = ",".join(str(w) for w in variables)
    body = f"ring R=0,({names}),dp;option(redSB);\n"
    body += "ideal I=" + ",".join(map(str, gens)) + ";\n"
    body += """
ideal G=std(I);
"CHART",size(G),dim(G);
for(int i=1;i<=size(G);i++){string(leadmonom(G[i]));}
"""
    if tests:
        body += "ideal tests=" + ",".join(map(str, tests)) + ";\n"
        body += '"TESTS",size(reduce(tests,G));\n'
    body += '"END";\nquit;\n'
    lines = run_singular(body)
    size, dimension = expected
    assert lines[0] == ["CHART", str(size), str(dimension)], lines[:2]
    assert lines[size + 1 :] == ([["TESTS", "0"]] if tests else []) + [["END"]]
    leads = [flint.fmpq_mpoly("".join(line), ctx) for line in lines[1 : size + 1]]
    assert all(len(p) == 1 for p in leads)
    # Maximum dimension of coordinate subspaces in the initial scheme.
    names = names.split(",")
    supports = {
        tuple(Q.NAMES[j] for j, b in enumerate(next(iter(p.to_dict()))) if b)
        for p in leads
    }
    assert all(set(S) <= set(names) for S in supports)
    independent = lambda U: all(not set(S) <= set(U) for S in supports)
    assert not any(map(independent, combinations(names, dimension + 1)))
    witness = next(filter(independent, combinations(names, dimension)))
    return dict(
        variables=names,
        inputs=len(gens),
        digest=Q.digest_polynomials(gens),
        basis_size=size,
        dimension=dimension,
        minimal_supports=sorted(
            list(S) for S in supports if not any(set(T) < set(S) for T in supports)
        ),
        witness=list(witness),
        zero_normal_forms=list(map(str, tests)),
    )


def bounds(rational):
    first = list(strip(specialize(rational, {12: 0}), []))
    second = list(strip(specialize(rational, {15: 0}), []))
    # h stands for H=h_original/n=s_original/t on this stratum.
    both = specialize(rational, {12: n * t, 11: n * h, 19: t * h})
    third = list(strip(both, [n, t, 2 * h + 1]))
    fourth = list(strip(specialize(both, {11: Z - F(1, 2)}), [n, t]))
    tests = [n - t**3 - 2 * e * (2 * t**3 + B * t - 1), A * t + n * (t**3 + B * t + 1)]
    return dict(
        z_zero=chart(first, [A, B, n, t, h, s, e], (54, 2)),
        e_zero=chart(second, [A, B, n, t, h, s, z], (52, 2)),
        H_open=chart(third, [A, B, n, t, h, e], (100, 2)),
        H_fixed=chart(fourth, [A, B, n, t, e], (5, 3), tests),
    )


def graph(eqs, co, den, alpha, Y):
    # Euler scaling by t clears the last denominator.
    b = (k - 1) * e
    N = t**3 + 2 * e * (2 * t**3 + B * t - 1)
    A1 = -N * (t**3 + B * t + 1)
    a1 = (
        -(
            k * A1
            + ((k - 1) * N + 4 * b + 1) * B * t
            + ((k - 1) * (N + 3) + 12 * b) * t**3
        )
        / 2
    )
    values = [
        a1,
        Z,
        Z,
        Z,
        Z,
        A1,
        B * t,
        N * t,
        t * t,
        -N * t / 2,
        -t * t / 2,
        b * t,
        b * t * t,
        t,
        N * t * t,
        5 * N * t**3 / 4,
    ]
    sub = dict(zip(ORDER, values, strict=True))
    assert not any(specialize(eqs, sub))
    alpha0, Y0 = specialize(
        [alpha, Y], {5: 0, 3: 0, 9: N, 11: -N / 2, 19: -t / 2, 12: N * t, 15: b}
    )
    assert t * alpha0 - k * A1 / 2 == a1 and t * t * Y0 == values[-1]
    raw = specialize(co, sub)
    assert den and all(not den.derivative(i) for i in ORDER)
    assert raw[125] == den and raw[103] == -k * den
    assert all(not p % den for p in raw)
    tensor = [p // den for p in raw]
    g = V.combine({j: p for j, p in enumerate(tensor) if p}, E)
    assert not P.sparse_column(P.linearized(g, g))
    assert all(not pfaffian(g, 0, 1, 2, j) for j in (3, 4))
    return dict(
        parameters=["x15=epsilon", "x17=B", "x20=t", "y6=kappa"],
        Euler_scaled_coordinates=list(map(str, values)),
        Euler_digest=Q.digest_polynomials(tensor),
        Jacobi_and_Pfaffians_zero=True,
    )


def compute():
    eq, co, den = model()
    G = low_degree(eq)
    rational, alpha, Y = reduce_chart(G)
    charts = bounds(rational)
    result = graph(eq, co, den, alpha, Y)
    return dict(
        order=[Q.NAMES[i] for i in ORDER],
        parameter="y6",
        input_digest=Q.digest_polynomials(eq),
        basis_through_weight_three=len(G),
        a=str(alpha),
        y=str(Y),
        necessary=list(map(str, rational)),
        charts=charts,
        graph=result,
    )


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print(
        "PASS: general Omega8 polar chart, four bounds, full Euler Jacobi and Pfaffians."
    )
