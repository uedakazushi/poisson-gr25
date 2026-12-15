#!/usr/bin/env python3
"""Pfaffian identities for the nodal quintic and scroll."""
import sympy as S
from polyvectors import B, Z, add, badd, entry, mul
from verify_sixfold_axis_linear import point


def main():
    bivector = point(7)
    for j, a in zip((164, 177, 210, 215, 232, 250), (1, -1, 1, 1, -1, 1)):
        bivector = badd(bivector, B[j], a)

    def pfaffian(indices):
        if not indices:
            return {Z: 1}
        out = {}
        for k in range(1, len(indices)):
            a = entry(bivector, indices[0], indices[k])
            b = pfaffian(indices[1:k] + indices[k + 1:])
            out = add(out, mul(a, b), (-1) ** (k + 1))
        return out

    x = S.symbols("x:6")
    z = S.Symbol("z")
    f = z**5 - 10 - 10 * (x[0] * z**2 + x[2] * z**3 + x[4] * z**4)
    g = 1 + x[1] * z + x[3] * z**2 + x[5] * z**3
    result = S.Poly(-S.resultant(f, g, z), *x).as_dict()
    assert len(result) == 93
    assert result == pfaffian(list(range(6)))
    print("x_L7 nodal quintic resultant verified (93 terms)")
    bivector = point(9)
    for j, a in zip((97, 159, 177, 210, 215, 224, 250, 255), (-1, 1, 1, -1, -1, -1, 1, 1)):
        bivector = badd(bivector, B[j], a)
    p = pfaffian(list(range(6)))
    assert len(p) == 77
    f = S.Poly.from_dict(p, *x).as_expr()
    u, t = S.symbols("u t")
    g = f.subs({
        x[0]: -t * x[1] - u / (10 * t) - t**2,
        x[2]: -t * x[3] - u / 10,
        x[4]: -t * x[5] - 1 / (10 * t) + u * t / 10,
    })
    assert S.expand(g) == 0
    print("x_L9 nodal scroll incidence verified (77 terms)")


if __name__ == "__main__":
    main()
