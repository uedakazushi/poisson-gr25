#!/usr/bin/env python3
"""Large subsets of the positive model with two vertical Pfaffian 3-jets zero.

Compute over Q. Two ideal quotients suffice in each chart. Check the
annihilations by normal forms as well as the dimension of the residual set.
"""

from argparse import ArgumentParser
import json
from pathlib import Path
import subprocess
import tempfile

from verify_fivefold_qstar_e2_bound import (
    CTX,
    X,
    ZERO,
    Q,
    V,
    restore,
    pf_coefficients,
    remove_linear,
    candidates,
)

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_qstar_pf_bound.json")
INDICES = (0, 1, 2, 3, 5, 6, 7, 9, 10, 15, 16, 17, 18, 19, 20, 22, 24)


def constraints():
    source, m = Q.reconstruct()
    expected = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == expected[k] for k in source)
    q = V.combine(restore(m, X), m["E"])
    z = X.copy()
    assert not any(remove_linear(z, pf_coefficients(q, 1), (4, 8, 11, 12, 13, 14, 21)))
    quad = [p.compose(*z) for p in pf_coefficients(q, 2)]
    quad = remove_linear(z, quad, (23, 25, 26, 27, 28))
    assert tuple(i for i, p in enumerate(z) if p == X[i]) == INDICES
    q = V.combine(restore(m, z), m["E"])
    pos = [p.compose(*z) for w in range(2, 6) for p in m["equations"][w]]
    assert len(pos) == 137
    eqs = pos + quad + pf_coefficients(q, 3)
    return z, [p for p in eqs if p]


def charts():
    a, u, v, b, h, c, p, d, k, e, r, _ell, _q, s, t, y, w = [X[i] for i in INDICES]
    common = [p, h, c, k, b - d, w, y + d * d, u - e, v + r, r - e * t]
    outer = {
        "B1": common + [2 * a + d + t * t],
        "B2": common + [s - t],
        "B3": common + [e],
    }
    yield "outer", {18: 1}, outer, [5, 5, 5], (228, 12, 197, 196), (3, 3)
    T = candidates(True)
    side = {
        "T3": T[2],
        "T6": T[5],
        "T4": T[3],
        "T5": T[4],
        "Lminus": [
            2 * s - t,
            k,
            c,
            h,
            v + 5 * r,
            u + e,
            b - d - 2 * e * t,
            b * d + y - 6 * w,
            r * t * t + w,
        ],
        "T7": T[6],
        "T13": [w, r, e, k, c, h, b - d, v, u, y + d * d],
    }
    yield "side", {7: 0, 18: 0, 17: 1}, side, [4, 4, 4, 4, 5, 4, 4], (
        234,
        71,
        146,
        135,
    ), (4, 3)
    R = candidates(False)
    center = {
        "BOmega": R[2],
        "L1": [t, s, k, c, v + 5 * r, u - 5 * e, b * d + y - 6 * w],
        "M0": R[5],
        "BE": [t, k, v + r, u - e, 2 * a + d, b * d + c * s + y - 2 * w],
        "L2": [2 * s - t, r, e, 2 * c + k, v, u, b * d + 9 * c * s + y - 6 * w],
    }
    yield "center", {7: 0, 18: 0, 17: 0, 5: 0}, center, [7, 6, 5, 7, 6], (
        285,
        34,
        155,
        58,
    ), (5, 4)


def run_singular(script):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "pf_bound.sing"
        path.write_text(script)
        out = subprocess.run(
            ["Singular", "-q", str(path)],
            stderr=subprocess.STDOUT,
            stdout=subprocess.PIPE,
            text=True,
            check=True,
        ).stdout
    return [
        line.split()
        for line in out.splitlines()
        if line.strip() and not line.lstrip().startswith("//")
    ]


def verify_chart(equations, fixed, sets, dims, sizes, residual_dims):
    z = X.copy()
    for i, t in fixed.items():
        z[i] = CTX.constant(t)
    eqs = [p.compose(*z) for p in equations]
    eqs = [p for p in eqs if p]
    names = [str(X[i]) for i in INDICES if i not in fixed]
    script = f'ring R=0,({",".join(names)}),dp; option(redSB);\n'
    script += "ideal I=" + ",".join(map(str, eqs)) + ";\n"
    script += 'ideal G=std(I);"ideal",size(G),dim(G);\n'
    for i, (key, gen) in enumerate(sets.items(), 1):
        script += f"ideal K{i}=std(ideal(" + ",".join(map(str, gen)) + "));\n"
        script += f'"{key}",dim(K{i}),size(reduce(G,K{i}));\n'
    script += "ideal J=K1;\n"
    for i in range(2, len(sets) + 1):
        script += f"J=std(intersect(J,K{i}));\n"
    script += """
"intersection",size(J);
ideal H;int i;int j;int errors;
for(i=1;i<=2;i++){
    H=std(quotient(G,J));
    errors=0;
    for(j=1;j<=size(J);j++){
        errors=errors+size(reduce(H*J[j],G));
    }
    "residual",i,size(H),dim(H),errors;
    G=H;
}
"END";
quit;
"""
    lines = run_singular(script)
    result = [["ideal", str(sizes[0]), str(max(dims))]]
    result += [[key, str(d), "0"] for key, d in zip(sets, dims, strict=True)]
    result += [["intersection", str(sizes[1])]]
    for i, dim in enumerate(residual_dims, 1):
        result += [["residual", str(i), str(sizes[i + 1]), str(dim), "0"]]
    assert lines == result + [["END"]], lines[:16]
    return dict(
        variables=names,
        equations=len(eqs),
        sha256=Q.digest_polynomials(eqs),
        candidates={k: list(map(str, g)) for k, g in sets.items()},
        singular=result,
    )


def compute():
    z, eqs = constraints()
    data = dict(substitution=list(map(str, z)))
    for key, *arguments in charts():
        data[key] = verify_chart(eqs, *arguments)
        print(key, "PASS", flush=True)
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
    print("PASS: vertical Pfaffian 3-jets, all three charts over Q")
