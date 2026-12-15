#!/usr/bin/env python3
"""Rational samples and open orbit tests on the sixteen Omega_8 surfaces.

In the list of eight coordinates the symbol e stands for e/(kappa-1).
All samples are evaluated before any Euler rescaling, so q stays one.
"""

from argparse import ArgumentParser
import json
import sympy as S
from verify_fivefold_omega8_model import (
    Q,
    L,
    V,
    P,
    E,
    weights,
    lie,
    F,
    IDS,
    model,
    pfaffian,
)
from verify_fivefold_omega8_open import ranks
from verify_fivefold_omega8_surfaces import families, param

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_omega8_samples.json")
AT = dict(k=2, B=3, A=2, s=2, t=2, n=3, r=3, H=2, z=5, e=2)
SURFACES = "Z2 Z3 Z4 Z6 Z9 P1 P2 P3 P6 E1 E2 E3 E4 E5 E7 E8".split()


def point(label, **given):
    assert set(given) <= AT.keys()
    params = AT | given
    values = param(dict(families())[label])[3]
    sub = {S.Symbol(i): S.Rational(str(v)) for i, v in params.items()}
    x = [F(0)] * 29
    for j, m in zip(IDS + [28], values, strict=True):
        x[j] = F(str(S.sympify(m).subs(sub)))
    assert x[18] == 1
    return x


def raw(label, **given):
    x = point(label, **given)
    eq, co, den = model()
    d = den(*x)
    assert d and not any(p(*x) for p in eq)
    return {i: y / d for i, p in enumerate(co) if (y := p(*x))}


def sample(label, **given):
    g = V.combine(raw(label, **given), E)
    assert not P.sparse_column(P.linearized(g, g))
    assert not any(pfaffian(g, 0, 1, 2, i) for i in (3, 4))
    return g


def check_open(label):
    pi = sample(label)
    orbital = [P.sparse_column(P.lie_derivative(v, pi)) for v in lie]
    orbital.append(P.sparse_column(pi))
    constants = [
        {pos: b for pos, b in col.items() if not any(pos[1])} for col in orbital
    ]
    jacobi = [P.sparse_column(P.linearized(pi, v)) for v in E]
    checks = dict(
        G=ranks(orbital[:-1]),
        H=ranks(orbital),
        evaluation=ranks(constants),
        Jacobi=ranks(jacobi),
    )
    assert [test["rank"] for test in checks.values()] == [
        13 if label == "P2" else 14,
        14,
        8,
        112,
    ]
    x = point(label)
    return dict(section=[str(x[j]) for j in IDS], **checks)


def compute():
    return dict(
        parameters=AT,
        orbits={label: check_open(label) for label in ("Z6", "P2", "E2", "E4")},
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print("PASS: four smooth open H-orbits of dimension 14 in the Omega_8 locus.")
