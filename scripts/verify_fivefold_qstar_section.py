#!/usr/bin/env python3
"""Seven hyperplanes and the high-tangent locus at q_*.

Only ideal relations are used to bound the weight-six quotient over F_31.
Six independent evaluations certify equality. The whole intrinsic Jacobi
derivative is checked at all six rays. Use --double for binary64 storage.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
import flint
import verify_fivefold_qstar_positive as Q

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates" / "fivefold_qstar_section.json"
)
P = 31
D = Q.PARAMETER_WEIGHTS
W = [
    0,
    -1,
    1,
    0,
    1,
    3,
    2,
    4,
    -2,
    0,
    2,
    -1,
    1,
    0,
    2,
    -1,
    1,
    -3,
    -4,
    -2,
    -2,
    -1,
    0,
    1,
    0,
    0,
    2,
    -2,
    -1,
]
FORMS = {
    0: {17: 21, 3: 29, 13: 29},
    5: {17: 18, 3: 30, 13: 17},
    9: {17: 6, 3: 21, 13: 29},
    7: {4: 10, 19: 14, 8: 10, 12: 17, 20: 16, 16: 29},
    2: {4: 2, 19: 24, 8: 20, 12: 28, 20: 24, 16: 22},
    11: {1: 11, 6: 29, 15: 10, 10: 7, 21: 29, 18: 3},
    14: {1: 24, 6: 12, 15: 4, 10: 21, 21: 11, 18: 25},
}
POINTS = [
    [0] * 22 + [a, 0, 1, b, 0, 0, 0] for a, b in [(2, 0), (2, -4), (6, 0), (0, -2)]
]
POINTS.append(
    [
        0,
        0,
        4,
        0,
        26,
        0,
        0,
        19,
        0,
        0,
        0,
        0,
        1,
        0,
        0,
        0,
        5,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        27,
        0,
        0,
    ]
)
POINTS.append(
    [
        0,
        29,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        23,
        0,
        0,
        0,
        23,
        0,
        0,
        17,
        0,
        0,
        25,
        0,
        0,
        0,
        0,
        0,
        5,
        0,
    ]
)
DTYPE = np.float32


def residue(a):
    a = flint.fmpq(a)
    return int(a.p) * pow(int(a.q), -1, P) % P


def fixed_pencils():
    """Restrict the orbit equations for Xi_6 to the four smooth charts."""
    from sympy import symbols, Rational, factor, expand
    import verify_fivefold_qstar_pencils as C

    a, b, c, d, e, u, v = symbols("a b c d e u v")
    E = Q.local_basis()[0]

    def evaluation(row):
        tensor = C.V.combine(row, E)
        return [
            sum(
                Rational(str(cf))
                * a ** m[0]
                * b ** m[1]
                * c ** m[2]
                * d ** m[3]
                * e ** m[4]
                for m, cf in C.P.entry(tensor, i, j).items()
            )
            for i, j in C.CHART_PAIRS
        ]

    r, s = 1 - 8 * a * c, 1 - 8 * b**2
    D2 = s * d + 8 * a * b * e
    E2 = s * e + 8 * b * c * d
    D3 = (r - 8 * b**2) * d + 8 * a * b * e
    E3 = (r - 8 * b**2) * e + 8 * b * c * d
    D4 = (1 - 4 * a * c - 4 * b**2) * d + 4 * a * b * e
    E4 = (1 - 4 * a * c - 4 * b**2) * e + 4 * b * c * d
    expected = [
        [0] * 4,
        [
            -4 * a * (r * d + 8 * a * b * e),
            4 * b * D2,
            -4 * b * E2,
            4 * c * (r * e + 8 * b * c * d),
        ],
        [
            4 * (b * v - 1) * z
            for z in (a * D3, -8 * a * b * c * d, 8 * a * b * c * e, -c * E3)
        ],
        [-8 * a * b**2 * d, 2 * b * D4, -2 * b * E4, 8 * b**2 * c * e],
    ]
    for slope, ns, answer in zip(C.SLOPES, C.NORMALS, expected, strict=True):
        row = evaluation(C.pencil(*slope))
        for z, normal in zip((u, v), ns):
            row = [p + z * q for p, q in zip(row, evaluation(normal))]
        A, B, D, F, C0, G, H, I, J, K = row
        assert B.subs({a: 0, b: 0, c: 0}) == 1
        minors = (
            D * B - A * (F + G),
            G * B - A * (I + H),
            H * B - C0 * (F + G),
            J * B - C0 * (I + H),
        )
        assert all(expand(x - y) == 0 for x, y in zip(minors, answer))
    return [[str(factor(z)) for z in row] for row in expected]


def prepare(model):
    ctx = flint.nmod_mpoly_ctx.get(Q.NAMES, modulus=P)
    forms = list(ctx.gens())
    inds = [i for i in range(29) if i not in FORMS]
    for i, row in FORMS.items():
        assert i < 22 and all(
            l < 22 and l in inds and (W[l] - W[i]) % 3 == 0 for l in row
        )
        forms[i] = sum(a * forms[l] for l, a in row.items())
    assert len(inds) == 22

    def cv(f):
        return ctx.from_dict({m: residue(a) for m, a in f.to_dict().items()})

    equations = []
    polynomials = []
    for d in range(2, 6):
        for f in model["equations"][d]:
            p = cv(f)
            polynomials.append(p)
            assert all(not p(*X) for X in POINTS)
            terms = p.compose(*forms).to_dict()
            chars = {sum(a * b for a, b in zip(W, m)) % 3 for m in terms}
            assert len(chars) == 1
            assert all(
                sum(a * b for a, b in zip(D, m)) == d and all(not m[i] for i in FORMS)
                for m in terms
            )
            # Four bits per variable: multiplication through weight six is addition.
            g = {
                sum(m[i] << (4 * j) for j, i in enumerate(inds)): int(a)
                for m, a in terms.items()
            }
            assert len(g) == len(terms)
            equations.append((d, chars.pop(), g))
    assert len(equations) == 137
    coeff = {i: cv(f) for i, f in model["coefficients"].items() if f}
    ranks = []
    positive_ranks = []
    direction = [0] * 29
    for i, a in {6: 1, 10: -2, 2: 10, 4: 2, 12: -4, 16: -2}.items():
        direction[i] = a
    obstructions = [int(f(*direction)) for f in polynomials[:7]]
    assert any(obstructions)
    for j, X in enumerate(POINTS):
        J = flint.nmod_mat(
            [[f.derivative(i)(*X) for i in range(29)] for f in polynomials], P
        )
        positive_ranks.append(J.rank())
        if j == 2:
            assert not (J * flint.nmod_mat([[x] for x in direction], P)).rank()
    assert positive_ranks == [22, 22, 21, 23, 24, 24]

    for X in POINTS:
        assert all(
            (X[i] - sum(a * X[l] for l, a in row.items())) % P == 0
            for i, row in FORMS.items()
        )
        E = model["E"]
        row = {i: flint.fmpq(int(p(*X))) for i, p in coeff.items() if p(*X)}
        actual = Q.P.badd(model["q"], Q.V.combine(row, E))
        assert all(
            not residue(c)
            for c in Q.P.sparse_column(Q.P.linearized(actual, actual)).values()
        )
        cols = [Q.P.sparse_column(Q.P.linearized(actual, e)) for e in E]
        keys = sorted(set().union(*cols))
        ranks.append(
            flint.nmod_mat(
                [[residue(c.get(a, 0)) for a in keys] for c in cols], P
            ).rank()
        )
    assert ranks == [110, 110, 109, 111, 110, 110]
    ev = flint.nmod_mat(
        [
            [X[22] ** 2, X[24] ** 2, X[25] ** 2, X[22] * X[24], X[26] ** 2, X[27] ** 2]
            for X in POINTS
        ],
        P,
    )
    assert ev.det()
    return (
        Quot(3, [W[i] % 3 for i in inds], [D[i] for i in inds], equations),
        ranks,
        int(ev.det()),
        positive_ranks,
        direction,
        obstructions,
    )


def dot(A, B):
    # Up to 18000 signed products, each of absolute value <=900.
    assert A.shape[1] == B.shape[0] and A.shape[1] <= 18000
    assert A.dtype == B.dtype == DTYPE
    assert np.abs(A).max(initial=0) < P and np.abs(B).max(initial=0) < P
    C = A @ B
    if C.size:
        for i, j in ((0, 0), (-1, -1)):
            assert C[i, j] == int(A[i, :].astype(np.int64) @ B[:, j].astype(np.int64))
    return C


def res(A):
    return (A.astype(np.int32) % P).astype(DTYPE)


def sub(A, B, C):
    assert np.abs(A).max(initial=0) < P
    return res(A - dot(B, C))


def rr(M):
    """Split rows recursively; FLINT does the small row reductions."""
    n, m = M.shape
    if n == 0 or m == 0:
        return [], np.empty((0, m), dtype=DTYPE)
    if n <= 64:
        A, r = flint.nmod_mat(M.astype(np.int32).tolist(), P).rref()
        if not r:
            return [], np.empty((0, m), dtype=DTYPE)
        a = np.asarray(A.tolist(), dtype=np.int32).astype(DTYPE)[:r].copy()
        return list(np.argmax(a != 0, axis=1)), a
    h = n // 2
    p, a = rr(M[:h])
    if len(p) == m:
        return p, a
    free = np.ones(m, bool)
    free[p] = False
    N = M[h:]
    b = sub(N[:, free], N[:, p], a[:, free])
    q, b = rr(b)
    if not q:
        return p, a
    q = np.flatnonzero(free)[q]
    a[:, free] = sub(a[:, free], a[:, q], b)
    ans = np.zeros((len(p) + len(q), m), dtype=DTYPE)
    ans[: len(p)] = a
    ans[len(p) :, free] = b
    idx = np.concatenate((p, q)).astype(int)
    order = np.argsort(idx)
    return idx[order].tolist(), ans[order]


def solve(T, B):
    n = len(T)
    if n <= 72:
        a = np.array(
            flint.nmod_mat(T.astype(np.int32).tolist(), P).inv().tolist(),
            dtype=np.int32,
        ).astype(DTYPE)
        B[:] = res(dot(a, B))
    else:
        h = n // 2
        solve(T[h:, h:], B[h:])
        B[:h] = sub(B[:h], T[:h, h:], B[h:])
        solve(T[:h, :h], B[:h])


class Quot:
    def __init__(self, k, w, d, fs):
        self.k = k
        self.w = w
        self.d = d
        self.fs = fs
        self.var = [1 << (4 * i) for i in range(len(w))]
        self.data = {(0, i): ([0] if i == 0 else [], {}, None) for i in range(k)}
        self.st = {0}
        self.records = []

    def step(self, h, r, *, select_extras=None):
        v = self.var
        st = self.st
        src = {
            i: self.data[h - d, (r - self.w[i]) % self.k]
            for i, d in enumerate(self.d)
            if d <= h
        }
        # Products of retained monomials and single variables span.
        # Through weight 5 include all columns for the original generators.
        bord = {m + v[i] for i, (basis, _, _) in src.items() for m in basis}
        cand = {m + v[i] for i, (_, red, _) in src.items() for m in red}
        if h <= 5:
            bord.update(cand)
        reg = sorted(bord - cand)
        piv = sorted(bord & cand)
        pivrow = []
        extras = []
        # One triangular rewrite per reducible border column. Other
        # ways of rewriting m give valid relations by subtraction. Pick
        # differences between components of the divisor graph only.
        # No assertion that they generate the entire ideal is required.
        for m in sorted(cand):
            div = [i for i in src if m & (15 * v[i]) and (m - v[i]) not in st]
            first = div[0]
            if m in bord:
                pivrow.append((first, m))
            if len(div) <= 1:
                continue
            A = [first]
            B = div[1:]
            while True:
                for i in A:
                    for j in B[:]:
                        if (m - v[i] - v[j]) not in st:
                            A.append(j)
                            B.remove(j)
                if not B:
                    break
                j = B.pop()
                extras.append((first, j, m))
                A = [j]
        eq = [g for d, t, g in self.fs if h == d and t == r]
        b = len(piv)
        f = len(reg)
        if select_extras is not None:
            extras = select_extras(extras, f)
        e = len(extras) + len(eq)
        assert len(pivrow) == b

        assert all(m in bord for g in eq for m in g)
        cols = {m: j for j, m in enumerate(piv + reg)}
        pos = {i: [cols[x + v[i]] for x in basis] for i, (basis, idx, z) in src.items()}
        # Solve T * pivot_monomials = Y * other_monomials, then
        # substitute into the difference rows and the new equations.
        T = np.eye(b, dtype=DTYPE)
        Y = np.zeros((b, f), dtype=DTYPE)
        posp = {i: np.flatnonzero(np.array(c) < b) for i, c in pos.items()}
        posf = {i: np.flatnonzero(np.array(c) >= b) for i, c in pos.items()}
        idxp = {i: np.array(c, dtype=int)[posp[i]] for i, c in pos.items()}
        idxf = {i: np.array(c, dtype=int)[posf[i]] - b for i, c in pos.items()}
        for l, (i, m) in enumerate(pivrow):
            _, idx, z = src[i]
            row = z[idx[m - v[i]]]
            T[l, idxp[i]] = -row[posp[i]]
            Y[l, idxf[i]] = row[posf[i]]
        if b and f:
            assert np.count_nonzero(np.tril(T)) == b and np.all(T.diagonal() == 1)
            solve(T, Y)
        del T
        rows = np.zeros((e, f), DTYPE)
        for a in range(0, e, 512):
            E = np.zeros((min(512, e - a), b + f), DTYPE)
            for j in range(a, min(e, a + 512)):
                if j < len(extras):
                    i, l, m = extras[j]
                    for u, sign in ((i, 1), (l, -1)):
                        _, idx, z = src[u]
                        E[j - a, pos[u]] += sign * z[idx[m - v[u]]]
                else:
                    for m, x in eq[j - len(extras)].items():
                        E[j - a, cols[m]] = x
            rows[a : a + len(E)] = sub(E[:, b:], -E[:, :b], Y)

        pivots, A = rr(rows)
        free = np.ones(f, bool)
        free[pivots] = False
        X = -A[:, free]
        G = sub(Y[:, free], -Y[:, pivots], X)
        norm = [m for j, m in enumerate(reg) if free[j]]
        index = {m: j for j, m in enumerate(piv + [reg[l] for l in pivots])}
        red = res(np.concatenate((G, X)))
        assert len(index) + len(norm) == len(bord)
        assert len(set(pivots)) == len(pivots)
        assert np.array_equal(A[:, pivots], np.eye(len(pivots), dtype=DTYPE))
        self.records.append(
            dict(
                weight=h,
                character=r,
                triangular=b,
                columns=f,
                rows=e,
                rank=len(pivots),
                remaining=len(norm),
                reduced_sha256=sha256(red.astype(np.uint8).tobytes()).hexdigest(),
            )
        )
        self.data[h, r] = (norm, index, red)
        self.st.update(norm)

    def run(self):
        sizes = []
        for h in range(1, 7):
            for r in range(self.k):
                self.step(h, r)
            sizes.append([len(self.data[h, r][0]) for r in range(self.k)])
            print("weight", h, "spanning sizes", sizes[-1], flush=True)
            for r in range(self.k):
                self.data.pop((h - 2, r), None)
        assert sizes[-1] == [6, 0, 0]
        return sizes


def main():
    global DTYPE
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--double", action="store_true")
    args = parser.parse_args()
    if args.double:
        DTYPE = np.float64
    assert __debug__ and np.finfo(DTYPE).nmant >= 23
    assert (P - 1) ** 2 * 18000 + P - 1 < 2**24
    source, model = Q.reconstruct()
    old = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == old[k] for k in source)
    q, ranks, det, positive_ranks, direction, obstructions = prepare(model)
    minors = fixed_pencils()
    print("Jacobi ranks", ranks, "evaluation determinant", det, flush=True)
    sizes = q.run()
    data = dict(
        prime=P,
        source="fivefold_qstar_positive.json",
        jacobi_ranks=ranks,
        weight_four_det=det,
        points=POINTS,
        linear_substitutions=FORMS,
        characters_mod_three=W,
        spanning_sizes=sizes,
        blocks=q.records,
        weight_six_dimension=6,
        positive_dimension=7,
        positive_modular_ranks=positive_ranks,
        tangent_vector_third=direction,
        quadratic_values=obstructions,
        pencil_incidence_equations=minors,
        tangent_at_least_18_positive_locus_dimension_upper_bound=7,
        full_local_dimension_bounds=[18, 20],
    )
    data = json.loads(json.dumps(data))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(CERTIFICATE.read_text()) == data
    print("PASS: six projective points modulo 31, full qstar dimension 18 to 20")


if __name__ == "__main__":
    main()
