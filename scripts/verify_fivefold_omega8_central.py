#!/usr/bin/env python3
"""Reduced solutions with q=z=h=s=0 over the generic Omega_8 point.

Check necessary relations by ideal membership over Q(kappa), a fourth
weight obstruction from the full bracket, and the converse on all graphs.
"""

from argparse import ArgumentParser
import json

from verify_fivefold_omega8_model import model, Q, P, V, X, Z, E, pfaffian
from verify_fivefold_qstar_pf_bound import run_singular

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_central.json")
INDICES = (0, 1, 2, 3, 8, 5, 17, 9, 20, 11, 19, 15, 16, 18, 12, 22, 28)
a, c, d, u, v, A, B, n, t, h, s, e, f, q, z, y, k = (X[i] for i in INDICES)
Y = y + u * u - u * v
CENTRAL = [(q, 0), (z, 0), (h, 0), (s, 0)]
ZERO = [(n, 0), (t, 0)]


def substitute(polynomials, pairs):
    values = list(X)
    for var, value in pairs:
        values[X.index(var)] = Z + value
    return [p.compose(*values) for p in polynomials]


def necessary(equations, chart):
    variables = [a, c, d, u, v, A, B, e, f, y]
    if chart == 0:
        fixed = ZERO
        expected = (21, 7)
        relations = [
            A * u,
            B * v,
            2 * A * (d + 2 * f) - B * (d - 4 * f),
            2 * B * (c + 2 * e) - A * (c - 4 * e),
            B**2 * (c + 2 * e),
            A**2 * (d + 2 * f),
            A * Y,
            B * Y,
            e * Y,
            f * Y,
        ]
    else:
        assert chart == 1
        variables.append(t)
        fixed = [(n, 1)]
        expected = (9, 3)
        relations = [t, e, f, u, B, y, d * A + k - 1, 2 * a - (k - 3) * v + A * (c + 1)]
    residual = [p for p in substitute(equations, fixed) if p]

    def polys(fs):
        return ",".join(map(str, fs))

    script = f"""
    ring R=(0,{k}),({polys(variables)}),dp;
    option(redSB);
    ideal G=std(ideal({polys(residual)}));
    ideal J={polys(relations)};
    "check",size(G),dim(G),size(reduce(J,G));
    "END";
    quit;
    """
    lines = run_singular(script)
    assert lines == [["check", *map(str, expected), "0"], ["END"]], lines
    return dict(
        variables=list(map(str, variables)),
        nonzero_equations=len(residual),
        equations_sha256=Q.digest_polynomials(residual),
        basis_size=expected[0],
        dimension=expected[1],
        relations=list(map(str, relations)),
        nonzero_remainders=0,
    )


def tensor(coefficients):
    return V.combine({i: p for i, p in enumerate(coefficients) if p}, E)


def obstruction(co, den):
    w = substitute(co, ZERO + [(A, 0), (B, 0), (e, 0), (f, 0)])
    pi = tensor(w)
    jac = P.sparse_column(P.linearized(pi, pi))
    row = P.triples.index((0, 3, 4))
    monomials = [(1, 2, 0, 0, 0, 0), (1, 1, 0, 0, 0, 0)]
    p, r = (jac[row, m] for m in monomials)
    assert p + u * r == 4 * (k - 1) * Y**2 * den**2
    return dict(
        triple=P.triples[row],
        monomials=monomials,
        combination="first + x3 * second",
        after_dividing_by_denominator_squared=str(4 * (k - 1) * Y**2),
    )


def graphs():
    yield "D0.1", ZERO + [(u, 0), (B, 0), (y, 0), (c, 4 * e), (d, -2 * f)]
    yield "D0.2", ZERO + [(u, 0), (v, 0), (c, 0), (d, 0), (e, 0), (f, 0), (y, 0)]
    yield "D0.3", ZERO + [(A, 0), (B, 0), (y, u * (v - u))]
    yield "D0.4", ZERO + [(v, 0), (A, 0), (y, -(u**2)), (c, -2 * e), (d, 4 * f)]
    # On D1, A is a unit. Euler dilation by A clears the pole of d.
    yield "D1", [
        (n, A),
        (t, 0),
        (e, 0),
        (f, 0),
        (u, 0),
        (B, 0),
        (y, 0),
        (c, c * A),
        (d, 1 - k),
        (a, A * ((k - 3) * v - A * (c + 1)) / 2),
        (v, v * A),
        (A, A * A),
    ]


def compute():
    eq, co, den = model()
    assert len(eq) == 168 and len(co) == 126 and co[125] == den and den
    residual = substitute(eq, CENTRAL)
    coefficients = substitute(co, CENTRAL)
    result = dict(
        parameter=str(k),
        central=[str(var) for var, _ in CENTRAL],
        D0=necessary(residual, 0),
        D1=necessary(residual, 1),
        obstruction=obstruction(coefficients, den),
        graphs={},
    )
    for name, changes in graphs():
        assert not any(substitute(residual, changes))
        rr = substitute(coefficients, changes)
        pi = tensor(rr)
        assert not P.sparse_column(P.linearized(pi, pi))
        for j in (3, 4):
            assert not any(pfaffian(pi, 0, 1, 2, j).values())
        result["graphs"][name] = dict(
            substitution={str(var): str(p) for var, p in changes},
            Euler_numerators_sha256=Q.digest_polynomials(rr),
            Jacobi_zero=True,
            both_horizontal_Pfaffians_zero=True,
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print(
        "PASS: Omega_8 central charts, fourth weight obstruction and all five graphs."
    )
