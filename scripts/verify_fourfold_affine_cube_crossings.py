#!/usr/bin/env python3
"""Full local models at the two affine cube-modular vertical orbits.

The input consists of the Euler basis and the intrinsic Jacobi equations.
All model coefficients and the tests for scheme structure are over Q.
"""

from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from itertools import product
from collections import Counter
import tempfile
import subprocess
import json
import re
import flint
import sympy as S
import verify_fourfold_affine_cube_membership as A
import verify_fourfold_cubic_nine_orbits as O

F, R, P, L, Q = A.F, A.R, A.P, A.L, A.Q
CERTIFICATE = (
    Path(__file__).resolve().parents[1]
    / "certificates/fourfold_affine_cube_crossings.json"
)
n = 56
qminus = {34: -S.Rational(5, 6), 51: -S.Rational(1, 6), 52: -S.Rational(1, 3), 42: 1}
qplus = {34: S.Rational(2, 3), 51: -S.Rational(1, 6), 52: -S.Rational(1, 3), 45: 1}
POINTS = {
    "minus": [
        (1, "308/27", "8/3", "-80/9", "128/9"),
        (1, "-8/3", "-2/3", "40/3", "256/3"),
        (1, "224/27", 10, "160/3", "640/3"),
    ],
    "plus": [
        (0, 1, "-16/27", "8/3", "1816/81", "28/3"),
        (1, "-5/4", "13/12", -2, "1/2", "-41/16"),
        (0, 1, 1, "-37/2", -1854, 3),
    ],
}


def prepare():
    global basis, actions, rows, degs
    basis, span, fields = F.model()
    actions = R.euler_actions(basis, span, fields)
    rows = [
        {k: R.rational(v) for k, v in row.items()}
        for row in L.reduced_rows(F.coefficient_equations(basis))
    ]
    degs = [A.A.degree(v) for v in basis]
    assert len(rows) == 128 and len(basis) == n
    for i in range(n):
        assert all(set(actions[j][i]) <= {i} for j in (6, 7))


def mat(q):
    M = S.zeros(len(rows), n)
    for k, row in enumerate(rows):
        for (i, j), a in row.items():
            M[k, i] += a * q.get(j, 0)
            M[k, j] += a * q.get(i, 0)
    B = S.zeros(n, 9)
    for j, M0 in enumerate(actions):
        for i, a in O.action(q, M0).items():
            B[i, j] = a
    for i, a in q.items():
        B[i, 8] = a
    return M, B


def norms(q):
    M, B = mat(q)
    orb = B.T.rref()[1]
    Piv = [i for i in range(n) if i not in orb]
    I = M[:, Piv].rref()[1]
    I = [Piv[i] for i in I]
    free = [i for i in Piv if i not in I]
    J = M[:, I].T.rref()[1]
    return M, B, list(orb), I, list(J), free


def data(q):
    M, B, orb, I, J, free = norms(q)
    if q == qminus:
        H = [
            S.Rational(
                10
                + actions[6][i].get(i, 0)
                + S.Rational(7, 5) * actions[7][i].get(i, 0),
                2,
            )
            for i in range(n)
        ]
    else:
        H = [
            S.Rational(8 + actions[6][i].get(i, 0) + actions[7][i].get(i, 0), 2)
            for i in range(n)
        ]
    assert all(a.q == 1 for a in H)
    H = list(map(int, H))
    T = sorted(free, key=lambda i: H[i])
    W = [H[i] for i in T]
    X = list("xyzuvw")[: len(T)]
    R = flint.fmpq_mpoly_ctx.get(X)
    z = lambda a: flint.fmpq(str(a))
    phi = [R.constant(z(q.get(i, 0))) for i in range(n)]
    for i, x in zip(T, R.gens()):
        phi[i] = x
    print("free", T, W, flush=True)
    inv = M[J, I].inv()

    def eq(k):
        return sum(
            (z(a) * phi[i] * phi[j] for (i, j), a in rows[k].items()), R.constant(0)
        )

    def weight(k):
        U = {H[i] + H[j] for i, j in rows[k]}
        assert len(U) == 1
        return next(iter(U))

    for d in sorted(set(H[i] for i in I)):
        piv = [k for k, i in enumerate(I) if H[i] == d]
        pivR = [k for k, j in enumerate(J) if weight(j) == d]
        assert len(piv) == len(pivR)
        U = [eq(J[k]) for k in pivR]
        for k in piv:
            phi[I[k]] -= sum(z(inv[k, l]) * v for l, v in zip(pivR, U))
    assert all(not eq(k) for k in J)
    assert all(not H[i] for i in q)
    for f, d in zip(phi, H):
        assert all(sum(i * w for i, w in zip(m, W)) == d for m in f.to_dict())
    E = [f for k in range(len(rows)) if (f := eq(k))]
    return T, W, X, phi, E


def singular_script(name, E):
    minus = name == "minus"
    ring = "(v,u,z,y,x),wp(4,3,2,2,1)" if minus else "(w,v,u,z,x,y),wp(3,3,2,2,1,1)"
    t = "x" if minus else "y"
    lines = [
        'LIB "elim.lib";ring r=0,' + ring + ";option(redSB);",
        "ideal I=" + ",".join(map(str, E)) + ";",
        "ideal J=std(I);int i;",
        'print("startJ");for(i=1;i<=size(J);i++){print(string(leadexp(J[i])));}',
        'print("startK");ideal K=std(sat(J,'
        + t
        + "));for(i=1;i<=size(K);i++){print(string(leadexp(K[i])));}",
        'print("checks");',
    ]
    if minus:
        lines.append("""
ideal B=y-308/27*x^2,z-8/3*x^2,u+80/9*x^3,v-128/9*x^4;
ideal A=y+8/3*x^2,z+2/3*x^2,u-40/3*x^3,v-256/3*x^4;
ideal C=y-224/27*x^2,z-10*x^2,u-160/3*x^3,v-640/3*x^4;
ideal Z=C;
""")
    else:
        lines.append("""
ideal A=y+5/4*x,z-13/12*x2,u+2x2,v-1/2*x3,w+41/16*x3;
ideal B=x,z+16/27*y2,u-8/3*y2,v-1816/81*y3,w-28/3*y3;
ideal C=x,u+z/2+18y2,v-90zy+1944y3,w-3zy;
ideal Z=C,z-108y2;
""")
    lines.append("""
ideal D=std(intersect(intersect(A,B),C));
size(reduce(J,D));
size(reduce(D^3,K));
size(reduce(D^2,K));
size(reduce(D*Z^3,K));
size(reduce(D*Z^2,K));
print("startD");for(i=1;i<=size(D);i++){print(string(leadexp(D[i])));}
print("orders");
""")
    if minus:
        lines.append("size(reduce((207u-1470zx+675yx-1940x3)^4,J));")
    else:
        lines.append("size(reduce((4xy+5x2)^5,J));")
    marker = "v" if minus else "ux"
    lines.append(
        "for(i=1;i<=size(K);i++){if(leadmonom(K[i])=="
        + marker
        + '){size(reduce(K[i]^3,J));}} print("done");quit;'
    )
    return "\n".join(lines)


def read_leads(s, n):
    L = [tuple(map(int, r.split(","))) for r in s.strip().splitlines()]
    assert all(len(m) == n for m in L)
    return sorted(L)


def basis_series(L, W):
    # Partition the complement of the initial ideal by capping each exponent
    # at the largest exponent in that variable. A capped exponent gives a
    # geometric series, an uncapped one contributes only its initial term.
    B = [max(z) for z in zip(*L)]
    groups = Counter()
    for i in product(*(range(b + 1) for b in B)):
        if any(all(a <= b for a, b in zip(m, i)) for m in L):
            continue
        F = tuple(W[j] for j, e in enumerate(i) if e == B[j])
        groups[F, sum(a * b for a, b in zip(i, W))] += 1
    t = S.Symbol("t")
    return S.cancel(
        sum(m * t**d / S.prod(1 - t**e for e in f) for (f, d), m in groups.items())
    )


def verify_ideals(name, E, singular):
    minus = name == "minus"
    W = (4, 3, 2, 2, 1) if minus else (3, 3, 2, 2, 1, 1)
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / "proof.sing"
        path.write_text(singular_script(name, E))
        result = subprocess.run(
            [singular, "-q", str(path)], text=True, capture_output=True, check=True
        )
        raw = result.stdout
        assert "?" not in raw and "error" not in raw.lower(), (
            raw[-1000:],
            result.stderr[-1000:],
        )
    start, j, k, c, d, o, end = re.split("startJ|startK|checks|startD|orders|done", raw)
    J, K, D = [read_leads(s, len(W)) for s in [j, k, d]]
    tests = list(map(int, c.split()))
    orders = list(map(int, o.split()))
    assert len(tests) == 5 and len(orders) == 2
    tests = [int(n > 0) for n in tests]
    orders = [int(n > 0) for n in orders]
    assert tests == [0, 0, 1, 0, int(not minus)] and orders == [1, 1]
    assert (len(J), len(K), len(D)) == ((41, 8, 5) if minus else (87, 8, 7))
    print(name, len(J), len(K), len(D), tests, orders, flush=True)
    a, b, h = [basis_series(L, W) for L in [J, K, D]]
    t = S.Symbol("t")
    tors = S.cancel(a - b)
    expected = (
        [0, 0, 0, 0, 1, 3, 10, 12, 20, 20, 24, 14, 6]
        if minus
        else [0, 0, 0, 3, 10, 21, 35, 49, 59, 58, 32]
    )
    assert tors == sum(j * t**i for i, j in enumerate(expected))
    assert sum(expected) == (110 if minus else 267)
    assert not S.cancel(
        b - h - ((t**3 + 3 * t**4) if minus else (t**2 + 2 * t**3)) / (1 - t)
    )
    assert not S.cancel(
        h
        - (
            (1 + 2 * t**2) / (1 - t)
            if minus
            else 1 / ((1 - t) * (1 - t**2)) + (t + t**2) / (1 - t)
        )
    )
    print("H_K", b, "H_D", h, "H_tors", tors, flush=True)
    return dict(
        J=J,
        K=K,
        D=D,
        checks=tests,
        orders=orders,
        K_series=str(b),
        D_series=str(h),
        torsion=str(tors),
    )


def sample(name, phi):
    result = []
    for idx, pt in enumerate(POINTS[name]):
        e = [flint.fmpq(str(a)) for a in pt]
        q = {i: S.Rational(str(f(*e))) for i, f in enumerate(phi) if f(*e)}
        d = max(degs[i] for i in q)
        M, B = mat(q)
        tangent = [d, n - M.to_DM().rank(), B[:, :8].to_DM().rank(), B.to_DM().rank()]
        assert (
            tangent
            == [
                [3, 8, 7, 8],
                [3, 8, 8, 8],
                [2, 10, 8, 8] if name == "minus" else [4, 9, 8, 9],
            ][idx]
        )
        if d == 3:
            top = F.linear_combination(
                basis, {i: Q(str(c)) for i, c in q.items() if degs[i] == 3}
            )
            assert R.V.R.pfaffian(top)
        result.append(
            dict(
                argument=list(map(str, pt)),
                degree_T_G_H=tangent,
                point={str(i): str(c) for i, c in q.items()},
            )
        )
    return result


def compute(singular):
    prepare()
    out = {}
    for name, q in [("minus", qminus), ("plus", qplus)]:
        M, B, orb, I, J, free = norms(q)
        assert not any(M * S.Matrix([q.get(i, 0) for i in range(n)]))
        assert len(orb) == 7 and B[:, :8].to_DM().rank() == 7
        T, W, X, phi, E = data(q)
        assert W == ([1, 2, 2, 3, 4] if name == "minus" else [1, 1, 2, 2, 3, 3])
        assert T == (
            [48, 40, 49, 46, 47] if name == "minus" else [48, 49, 40, 46, 41, 47]
        )
        if name == "plus":
            C = flint.fmpq_mpoly_ctx.get(["y", "z"])
            y, z = C.gens()
            g = [
                C.constant(0),
                y,
                z,
                -z / 2 - 18 * y * y,
                90 * z * y - 1944 * y**3,
                3 * z * y,
            ]
            assert not any(f.compose(*g) for f in E)
            # The embedded curve specializes the orbit of p_{-2}.
            endpoint = [0, 1, 108, -72, 7776, 324]
            q0 = {
                i: S.Rational(str(f(*endpoint)))
                for i, f in enumerate(phi)
                if f(*endpoint)
            }
            shifts = [
                (4, -S.Rational(1, 18)),
                (5, S.Rational(21, 2)),
                (0, S.Rational(1, 34992)),
                (1, -S.Rational(1, 23328)),
                (2, -S.Rational(17, 15552)),
                (3, S.Rational(107, 10368)),
            ]
            for i, shift in shifts:
                q0 = R.exponential(q0, actions[i], shift)
            R.equal_rows(q0, {2: -3265173504, 6: 6530347008, 42: S.Rational(9, 4)})
        samples = sample(name, phi)
        check = verify_ideals(name, E, singular)
        out[name] = dict(
            orbit=orb,
            columns=I,
            rows=J,
            free=T,
            weights=W,
            graph_sha256=sha256("\n".join(map(str, phi)).encode()).hexdigest(),
            equations_sha256=sha256("\n".join(map(str, E)).encode()).hexdigest(),
            equation_count=len(E),
            samples=samples,
            **check,
        )
        print(name, len(E), "complete", flush=True)
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--singular", default="Singular")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    out = json.loads(json.dumps(compute(args.singular)))
    if args.write:
        CERTIFICATE.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == out
    print("PASS: both affine cube crossings")
