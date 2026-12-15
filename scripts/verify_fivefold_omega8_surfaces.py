#!/usr/bin/env python3
"""All reduced components of the q=1 section at general P_kappa.

Cover five charts over Q by intersections of rational graph ideals. Verify
the actual graphs by all intrinsic Jacobi and vertical Pfaffian identities.
In the parameter tuples e stands for epsilon=e_original/(kappa-1).
"""

from argparse import ArgumentParser
import json

import flint
import sympy as S

import verify_fivefold_omega8_polar as polar
from verify_fivefold_omega8_model import E, P, Q, V, model, pfaffian
from verify_fivefold_qstar_pf_bound import run_singular

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_surfaces.json")
AUX = {"Z1", "Z5", "Z7", "Z8", "E6"}
A, B, n, t, h, s, e, z, H, r, k = S.symbols("A B n t h s e z H r k")
slots = A, B, n, t, h, s, e, z
SLOT = {A: 5, B: 17, n: 9, t: 20, h: 11, s: 19, e: 15, z: 12, H: 11, r: 16}


def families():
    """Yield the label and A, B, n, t, h, s, epsilon, z on a dense open."""

    def Z0(A=0, B=B, n=0, t=0, h=0, s=0, e=0, z=0):
        return A, B, n, t, h, s, e, z

    yield "Z1", Z0(A=A)
    yield "Z2", Z0(t=-s, s=s)
    yield "Z3", Z0(t=2 * s, s=s)
    yield "Z4", Z0(t=4 * s, s=s)
    yield "Z5", Z0(A=-5 * B, n=1, h=-S.Rational(3, 2))
    yield "Z6", Z0(A=-48 * s * s, s=s, t=-4 * s)
    yield "Z7", Z0(A=-3 * B, n=1, h=-1, e=-S.Rational(1, 4))
    yield "Z8", Z0(t=-2 * s, s=s, e=-4 * s**3 / (16 * s**3 + 2 * B * s + 1))
    yield "Z9", Z0(s=s, e=4 * s**3 / (2 * B * s + 3))

    def P0(A, B, n, H, e, z=None):
        return A, B, n, t, H * n, H * t, e, n * t if z is None else z

    m = t**3
    yield "P1", P0(-(3 * m + 2) * t**2, -(2 * m + 3) / t, m, S.Rational(3, 2), e)
    b = (1 - n) * (n + 3 * t**3) / (2 * n * t)
    yield "P2", P0(4 * (1 - n) * t**2 - 3 * b * n, b, n, -1, -n / (2 * n + 2))
    yield "P3", P0(-2 * (m * H + 1) * t**2, -2 * (m + H) / t, m, H, -m / (2 * m + 2))
    yield "P6", P0(2 * (m - 1) * t**2 + B * m, B, m, 0, 3 * m / (4 * B * t + 2 * m - 6))
    yield "E1", Z0(A=-2 * r * (r * s + 1), B=-2 * (r**2 + s) / r, h=r * s, s=s, z=r * r)
    yield "E2", Z0(
        A=64 * s**3 * B + 6 * 256 * s**5 - 24 * s**2,
        B=B,
        h=16 * s**3,
        s=s,
        z=256 * s**4,
    )
    yield "E3", Z0(A=B, B=B, z=z)
    b = (-20 * n * t**3 + 5 * t**3 - n * n + n) / (3 * n * t)
    yield "E4", P0(
        -5 * n * b - 28 * n * t**2 + 7 * t**2, b, n, -S.Rational(3, 2), 0, 4 * n * t
    )
    R = 9 * t**2 / 25
    yield "E5", P0(
        (21 * R**2 * t + 9 * R * B * t - 35 * R) / 15,
        B,
        t * R,
        -S.Rational(1, 10),
        0,
        R**2,
    )
    yield "E6", P0(-(t**5) - B * t**3 - t**2, B, t**3, -S.Rational(1, 2), 0, t**4)
    R = (2 * H - 1) ** 2 * t**2 / 4
    b = -2 * R - 2 * H * t / R
    yield "E7", P0(H * R * b * t + (4 * H - 1) * t**2 / 2, b, t * R, H, 0, R**2)
    b = 2 * r - 3 * t / r
    yield "E8", P0(
        2 * r - (3 * r * b * t + 9 * t**2) / 2, b, t * r, -S.Rational(1, 2), 0, r**2
    )
    yield "POL", P0(
        -n * (t**2 + B + 1 / t),
        B,
        n,
        -S.Rational(1, 2),
        (n - m) / (2 * (2 * m + B * t - 1)),
    )


def param(coords):
    """Return scaled model slots, parameters, Euler multiplier and unscaled entries including k."""
    A, B, n, t, h, s, ee, z = map(S.cancel, coords)
    e = (k - 1) * ee
    aa = (
        (k - 1)
        * ((n + 4 * h) * B - 2 * t**2 + 6 * t * s + 8 * s**2 + 2 * t * z + 6 * s * z)
        - 4 * e * B
        - 8 * e * t * t
        + 8 * s * e * t
        - k * A
        - B
    ) / 2
    y = n * t + 2 * n * s + h * s + z
    vals = list(map(S.cancel, (aa, 0, 0, 0, 0, A, B, n, t, h, s, e, e * t, 1, z, y, k)))
    vs = sorted(set().union(*(x.free_symbols for x in vals)), key=str)
    C = flint.fmpq_mpoly_ctx.get(tuple(str(j) for j in vs))

    def poly(x):
        return flint.fmpq_mpoly(str(S.expand(x)).replace("**", "^"), C)

    scale = S.lcm_list([x.as_numer_denom()[1] for x in vals[:-2]])
    wt = [1] * 15 + [2, 0]
    W = [C.constant(0)] * len(Q.NAMES)
    for j, v, w in zip((*polar.ORDER, 28), vals, wt, strict=True):
        W[j] = poly(S.cancel(v * scale**w))
    return W, vs, poly(scale), vals


def verify_solution(values, eqs, co, den):
    point, params, ratio, _ = param(values)
    assert ratio and not any(p.compose(*point) for p in eqs)
    denominator = den.compose(*point)
    assert denominator
    raw = [p.compose(*point) for p in co]
    assert all(not p % denominator for p in raw)
    coeff = [p // denominator for p in raw]
    assert coeff[125] == coeff[109] == coeff[122] == 1 and coeff[103] == -point[28]
    assert coeff[115] == ratio
    tensor = V.combine({i: p for i, p in enumerate(coeff) if p}, E)
    assert not P.sparse_column(P.linearized(tensor, tensor))
    assert all(not pfaffian(tensor, 0, 1, 2, i) for i in (3, 4))
    return dict(
        parameters=[str(v) for v in params if v != k],
        coordinates=list(map(str, values)),
        Euler_multiplier=str(ratio),
        Euler_digest=Q.digest_polynomials(coeff),
        full_Jacobi_and_both_Pfaffians_zero=True,
    )


def boundaries(rows):
    # The polar graph is written in terms of B,n,t on 2t^3+Bt-1 != 0.
    limits = {
        "Z1": ("POL", {n: -A * t}),
        "Z5": ("E4", {n: 1 - 3 * B * t}),
        "Z7": ("P2", {n: 1 - 2 * B * t}),
    }
    for label, (source, path) in limits.items():
        for p, v in zip(rows[source], rows[label], strict=True):
            expr = S.cancel(p.xreplace(path))
            assert expr.as_numer_denom()[1].subs(t, 0) != 0
            assert S.cancel(expr.subs(t, 0) - v) == 0
    for label, subs in [("Z8", {n: 0, t: -2 * s}), ("E6", {n: t**3})]:
        assert all(
            S.cancel(p.xreplace(subs) - v) == 0
            for p, v in zip(rows["POL"], rows[label], strict=True)
        )
    return dict(Z1="POL", Z5="E4", Z7="P2", Z8="POL", E6="POL")


def check_reparametrization(values, target, root=None):
    point = dict(zip(slots, target, strict=True))
    if point[t] != 0:
        point[H] = point[s] / point[t]
        point[r] = point[n] / point[t]
    elif point[s] != 0:
        point[r] = point[h] / point[s]

    def zero(expr):
        num, den = S.cancel(expr).as_numer_denom()
        if root is None:
            return num == 0
        assert S.rem(den, root**2 + root + 1, root) != 0
        return S.rem(num, root**2 + root + 1, root) == 0

    for p, v in zip(values, target, strict=True):
        num, den = p.as_numer_denom()
        assert not zero(den.xreplace(point))
        assert zero(num.xreplace(point) - v * den.xreplace(point))


def symmetries(label, values):
    A0, B0, N, T, h0, s0, w0, z0 = values
    # The three equations below vanish identically on the polar graph.
    residual = list(map(S.cancel, (2 * h0 + N, 2 * s0 + T, z0 - N * T)))
    assert any(residual)
    assert (z0 == 0) == label.startswith("Z")
    if z0 != 0:
        target = (
            B0 / z0,
            A0 / z0,
            T / z0,
            N / z0,
            s0 / z0,
            h0 / z0,
            w0 * T / z0,
            1 / z0,
        )
        check_reparametrization(values, target)
    rho = S.Symbol("rho")
    target = (rho * A0, rho * B0, N, rho**2 * T, h0, rho**2 * s0, w0, rho**2 * z0)
    check_reparametrization(values, target, rho)
    return dict(
        mirror_preserves_Euler_closure=bool(z0 != 0),
        order_three_preserves=True,
        polar_nonzero_equation=next(i for i, p in enumerate(residual, 1) if p),
    )


def model_poly(expr):
    """Write a chart expression in the common FLINT slots (H in h, r in f)."""
    p = S.expand(expr).xreplace({v: S.Symbol(Q.NAMES[i]) for v, i in SLOT.items()})
    return flint.fmpq_mpoly(str(p).replace("**", "^"), polar.ctx)


def setup(common, variables, fixed, units, auxiliary=False):
    """Specialize the 26 rational equations and divide only by chart units."""
    subs = {SLOT[v]: model_poly(x) for v, x in fixed.items()}
    eq = polar.specialize(common, subs)
    gens = list(polar.strip(eq, list(map(model_poly, units))))
    names = [Q.NAMES[SLOT[v]] for v in variables]
    assert len(names) == len(set(names))
    varlist = ",".join(names) + (",U" if auxiliary else "")
    body = f"ring R=0,({varlist}),dp;option(redSB);\n"
    body += "ideal I=" + ",".join(map(str, gens)) + ";\nideal G=std(I);\n"
    info = dict(
        variables=list(map(str, variables)),
        fixed={str(v): str(x) for v, x in fixed.items()},
        units=list(map(str, units)),
        inputs=len(gens),
        sha256=Q.digest_polynomials(gens),
    )
    return body, info


def split_zero_e(common):
    """Check the two impossible strata and the split on n*t*z nonzero."""
    results = {}
    for name, variables, subs, units, test, num in [
        ("n_zero", (A, B, s, z, t), {e: 0, n: 0, h: 0}, (z, t), t, 3),
        ("t_zero", (A, B, h, z, n), {e: 0, t: 0, s: 0}, (z, n), n, 3),
        (
            "both",
            (A, B, n, t, H, z),
            {e: 0, h: n * H, s: t * H},
            (z, n, t),
            (2 * H + 3) * (n**2 - z * t**2),
            99,
        ),
    ]:
        script, info = setup(common, variables, subs, units)
        script += f"ideal T={model_poly(test)};\n"
        script += '"CHECK",size(G),size(reduce(T,G));\n"END";\nquit;\n'
        lines = run_singular(script)
        assert lines == [["CHECK", str(num), "0"], ["END"]], lines[:8]
        results[name] = dict(**info, basis_size=num, zero_normal_form=str(test))
    return results


def graph_kernel(label, values, variables):
    """Eliminate one inverse in order to obtain the graph closure ideal."""
    row = dict(zip(slots, values, strict=True))
    if H in variables:
        row[H] = S.cancel(row[s] / row[t])
    if r in variables:
        row[r] = S.cancel(row[n] / row[t])
    if label == "E1":
        # On s != 0 take h,s as parameters in place of r,s.
        row = {v: S.cancel(p.subs(r, h / s)) for v, p in row.items()}
    expr = [row[v] for v in variables]
    free = set().union(*(p.free_symbols for p in expr))
    assert free <= set(variables) and all(row[v] == v for v in free)
    den = S.lcm_list([p.as_numer_denom()[1] for p in expr])
    assert den
    equations = [
        S.cancel(v - p).as_numer_denom()[0]
        for v, p in zip(variables, expr, strict=True)
        if v != p
    ]
    equations = [str(model_poly(f)) for f in equations] + [f"U*({model_poly(den)})-1"]
    cmd = "std(eliminate(ideal(" + ",".join(equations) + "),U))"
    return cmd, dict(
        free=sorted(map(str, free)), denominator=str(den), dimension=len(free)
    )


def cases():
    # Fields: name, affine coordinates, substitutions, removable factors,
    # product required nonzero, graph labels, sizes of both bases and exponent.
    yield (
        "Z",
        (A, B, n, t, h, s, e),
        {z: 0},
        (),
        1,
        [f"Z{i}" for i in range(1, 10)],
        (54, 21, 3),
    )
    yield (
        "P",
        (A, B, n, t, H, e),
        {z: n * t, h: H * n, s: H * t},
        (n, t, 2 * H + 1),
        n * t * e * (2 * H + 1),
        ["P1", "P2", "P3", "P6"],
        (100, 65, 1),
    )
    yield (
        "J",
        (A, B, h, s, z),
        {e: 0, n: 0, t: 0},
        (z,),
        z,
        ["E1", "E2", "E3"],
        (10, 11, 1),
    )
    yield (
        "K0",
        (A, B, n, t, z),
        {e: 0, h: -3 * n / 2, s: -3 * t / 2},
        (z, n, t),
        n * t * z,
        ["E4"],
        (11, 9, 1),
    )
    yield (
        "K1",
        (A, B, t, H, r),
        {e: 0, n: t * r, h: H * t * r, s: H * t, z: r**2},
        (r, t),
        r * t,
        ["E5", "E6", "E7", "E8"],
        (45, 38, 2),
    )


def check_cover(common, rows, variables, fixed, units, guard, labels, expected):
    size, intersection_size, power = expected
    script, info = setup(common, variables, fixed, units, True)
    # None of the ideals after elimination has the auxiliary variable U.
    script += '"BASIS",size(G),dim(G)-1;\nideal J=1;\n'
    checks = [["BASIS", str(size), "2"]]
    kernels = {}
    for label in labels:
        command, record = graph_kernel(label, rows[label], variables)
        kernels[label] = record
        script += f"ideal C{label}={command};\n"
        script += f'"{label}",dim(C{label})-1,size(reduce(G,C{label}));\n'
        script += f"J=std(intersect(J,C{label}));\n"
        checks.append([label, str(record["dimension"]), "0"])
    script += '"UNION",size(J),dim(J)-1;\n'
    checks.append(["UNION", str(intersection_size), "2"])
    script += f"poly guard={model_poly(guard)};\nint bound={power};\n"
    script += """
int i; int j; poly p; int bad;
for(i=1;i<=size(J);i++){
    p=1;
    for(j=1;j<=bound;j++){
        p=reduce(p*guard*J[i],G);
    }
    if(p!=0){bad++;}
}
"POWER",bound,bad;
"END";
quit;
"""
    checks.extend([["POWER", str(power), "0"], ["END"]])
    lines = run_singular(script)
    assert lines == checks, lines[:20]
    return dict(**info, guard=str(guard), closures=kernels, checks=lines)


def compute():
    eq, co, den = model()
    common, _, _ = polar.reduce_chart(polar.low_degree(eq))
    rows = {label: tuple(map(S.cancel, values)) for label, values in families()}
    assert len(rows) == 22
    splits = split_zero_e(common)
    coverage = {name: check_cover(common, rows, *data) for name, *data in cases()}
    inclusions = boundaries(rows)
    assert set(inclusions) == AUX
    identities = {}
    for label, values in rows.items():
        result = verify_solution(values, eq, co, den)
        if label not in AUX and label != "POL":
            assert len(result["parameters"]) == 2
            result.update(symmetries(label, values))
        identities[label] = result
    return dict(
        coordinate_order=["A", "B", "n", "t", "h", "s", "epsilon", "z"],
        epsilon_symbol="e",
        model_digest=Q.digest_polynomials(common),
        split_at_epsilon_zero=splits,
        coverage=coverage,
        closure_inclusions=inclusions,
        families=identities,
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
        "PASS: P_pol and sixteen surfaces at q=1, graph covers, all Jacobi and Pfaffian identities, symmetries."
    )
