#!/usr/bin/env python3
"""Full tangent cone and minimal 27-equation presentation at b_*.

v0.64, 2026-12-12. The two jet computations are over Q and Q(a).
The manuscript proves sufficiency using weights, actual components
and their local rings. Stabilization of finite jets is not assumed.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement as allpairs
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_boundary_local as B
from flint import fmpq_poly as Poly, fmpq as F
from functools import lru_cache

UNIT = Poly([1])


def rat(n, d):
    """Normalized quotient. Return a scalar for every constant."""
    assert d
    if not n:
        return F(0)
    if d.degree() == 0:
        if n.degree() == 0:
            return n[0] / d[0]
        return Rat(n / d[0], UNIT)
    g = n.gcd(d)
    if g.degree() != 0:
        n = n // g
        d = d // g
        if n.degree() == d.degree() == 0:
            return n[0] / d[0]
    l = d.leading_coefficient()
    if l != 1:
        n = n / l
        d = d / l
    return Rat(n, d)


class Rat:
    """Exact Q(a) field arithmetic with FLINT univariate polynomials."""

    __slots__ = ("p", "q")

    def __init__(s, p, q=UNIT):
        s.p = p
        s.q = q

    def __mul__(s, o):
        if isinstance(o, Rat):
            return rat(s.p * o.p, s.q * o.q)
        if not o:
            return F(0)
        if o == 1:
            return s
        return Rat(s.p * o, s.q)

    __rmul__ = __mul__

    def __add__(s, o):
        if not isinstance(o, Rat):
            if not o:
                return s
            t = s.p + s.q * o
            if s.q == UNIT and t.degree() <= 0:
                return t[0]
            return Rat(t, s.q)
        if s.q == o.q:
            return rat(s.p + o.p, s.q)
        return rat(s.p * o.q + s.q * o.p, s.q * o.q)

    __radd__ = __add__

    def __neg__(s):
        return Rat(-s.p, s.q)

    def __sub__(s, o):
        return s + (-o)

    def __rsub__(s, o):
        return (-s) + o

    def __truediv__(s, o):
        if isinstance(o, Rat):
            return rat(s.p * o.q, s.q * o.p)
        return Rat(s.p / o, s.q)

    def __rtruediv__(s, o):
        return rat(s.q * o, s.p)

    def __eq__(s, o):
        return isinstance(o, Rat) and s.p == o.p and s.q == o.q

    def __str__(s):
        return f"({s.p})/({s.q})"

    __repr__ = __str__


ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / "certificates/fivefold_bstar_cone.json"


def add(y, x, c=F(1)):
    for i, v in x.items():
        u = y.get(i, 0) + v * c
        if u:
            y[i] = u
        elif i in y:
            del y[i]


W = B.WEIGHTS
X = [1 << (i * 6) for i in range(len(W))]  # each exponent is below 64
ONE = F(1)


def ds(m):
    return [(m >> 6 * i) & 63 for i in range(len(W))]


def mul(m, v):
    return m & (63 * v)


@lru_cache(None)
def deg(m):
    return sum(ds(m))


@lru_cache(None)
def wt(m):
    return sum(i * j for i, j in zip(ds(m), W))


def key(m):
    return deg(m), -m


class Border:
    def __init__(self):
        self.d = 1
        self.basis = [0] + X
        self.table = {a: {a: ONE} for a in X}
        self.front = []
        self.cone = []
        self.steps = []
        self.piv = {}

    def step(self):
        """Lift from A/(m^d) to A/(m^(d+1)) via R/(m I+m^(d+1))."""
        d = self.d + 1
        base = self.basis
        standard = set(base)
        table = self.table
        candidates = {
            m + v
            for m in base
            for v in X
            if deg(m) == d - 1
            and all((m + v - t in standard) for t in X if mul(m + v, t))
        }
        front = set(self.front) | candidates

        @lru_cache(None)
        def nf(m):
            if m in standard or m in front:
                return {m: ONE}
            if deg(m) > d:
                return {}
            i = next(v for v in X if mul(m, v) and (m - v) not in standard)
            z = {}
            for k, a in table[m - i].items():
                add(z, nf(k + i), a)
            return z

        # For a border product, choose one reduction from the previous
        # stage. Commutators enforce the other choices, including on
        # nonstandard monomials via the projection to the previous stage.
        tbl = {m + v: nf(m + v) for m in base for v in X}
        pivots = {}

        def push(vec):
            if not vec:
                return
            vec = vec.copy()
            while vec:
                m = min(vec, key=key)
                c = vec.pop(m)
                if m not in pivots:
                    assert m in front, (d, ds(m), vec)
                    pivots[m] = {k: -v / c for k, v in vec.items()}
                    return
                add(vec, pivots[m], c)

        def times(m, v):
            if m in standard:
                return tbl[m + v]
            z = {}
            for k, a in table[m].items():
                add(z, tbl[k + v], a)
            return z

        for b in base:
            if deg(b) >= d - 1:
                continue
            for v, w in combinations(X, 2):
                if b + v in standard and b + w in standard:
                    continue
                l = times(b + v, w)
                r = times(b + w, v)
                if l != r:
                    u = l.copy()
                    add(u, r, -1)
                    push(u)
        comm = len(pivots)

        # Evaluate every term in the ideal using only the positive part of A.
        @lru_cache(None)
        def mult(m, n):
            if deg(m) + deg(n) > d:
                return {}
            if not m:
                return {n: ONE}
            if m + n in tbl:
                return tbl[m + n]
            i = next(v for v in X if mul(m, v))
            z = {}
            # first multiply m/i by n, then multiply its old image by i
            for a, coef in mult(m - i, n).items():
                if deg(a) < d:
                    add(z, times(a, i), coef)
            return z

        raw = defaultdict(dict)
        for j, u in enumerate(self.coeff):
            if not u:
                continue
            for k, v in enumerate(self.coeff[j:], j):
                if not v or (j, k) not in self.structure:
                    continue
                z = {}
                for m, a in u.items():
                    for n, b in v.items():
                        if deg(m) + deg(n) <= d and mult(m, n):
                            add(z, mult(m, n), a * b)
                if not z:
                    continue
                for t, c in self.structure[j, k].items():
                    add(raw[t], z, c)
        chosen = []
        lift = defaultdict(dict)
        for t, (row, z) in self.piv.items():
            if t in raw and raw[t]:
                h = raw[t].copy()
                for k, q in row.items():
                    add(raw[k], h, -q)
                for k, q in z.items():
                    add(lift[k], h, q)
        if self.piv:
            residual = raw
        else:
            lift = {k: v for k, v in raw.items() if k < 126}
            residual = {k: v for k, v in raw.items() if k >= 126}
        for t in sorted(residual):
            previous = len(pivots)
            push(residual[t])
            if len(pivots) > previous:
                chosen.append(t)
        order = sorted(pivots, key=key, reverse=True)

        def reduce(v):
            z = {}
            for k, a in v.items():
                if k in pivots:
                    add(z, pivots[k], a)
                else:
                    add(z, {k: a})
            return z

        for m in order:
            pivots[m] = reduce(pivots[m])
        self.table = {
            m: reduce(row) if m not in standard else row for m, row in tbl.items()
        }
        for i in range(126):
            self.coeff[i] = {k: v for k, v in self.coeff[i].items() if deg(k) == 1}
            add(self.coeff[i], reduce(lift.get(i, {})), -1)
        added = sorted(candidates - set(pivots), key=key)
        self.front = sorted(pivots, key=key)
        self.basis = self.basis + added
        self.d = d
        for m in self.front:
            if deg(m) == d:
                self.cone.append((m, pivots[m]))
        assert set(self.front) == front - set(added)
        self.steps.append(
            dict(
                degree=d,
                commutator_rank=comm,
                front=len(self.front),
                hilbert=len(added),
                new_jacobi_rank=len(chosen),
            )
        )
        if not self.piv:
            self.selected = chosen
        print(
            "order",
            d,
            "Hilbert value",
            len(added),
            "minimal relations through order",
            len(chosen),
            flush=True,
        )

    def relative(self, D, N, structure):
        # Center the very same slice at b_*+a(M6-2M7), holding x6=a.
        # The old Jacobian coordinates are fixed, so D_0(E_i) is one unit
        # vector for every selected image direction and D_0(M_i)=0.
        a = Rat(Poly([0, 1]))
        self.structure = structure
        direction = N[6].copy()
        add(direction, N[7], -2)

        def derivative(u):
            h = {}
            for i, ci in u.items():
                if i in D.selected:
                    add(h, {i: ci})
                for j, cj in direction.items():
                    add(
                        h,
                        self.structure.get(tuple(sorted((i, j))), {}),
                        ci * cj * a * (2 if i == j else 1),
                    )
            return h

        piv = {}

        def project(raw):
            raw = dict(raw)
            lift = {}
            for t, (row, c) in piv.items():
                if t in raw:
                    u = raw[t]
                    add(raw, row, -u)
                    add(lift, c, u)
            return raw, lift

        for i in D.selected:
            r, l = project(derivative({i: ONE}))
            assert r
            z = {i: ONE}
            add(z, l, -1)
            p = i if i in r else min(r)
            piv[p] = (
                {k: v / r[p] for k, v in r.items()},
                {k: v / r[p] for k, v in z.items()},
            )
        normals = []
        xs = []
        for i in [1, 5, 2, 3, 0, 4, 7, 8]:
            # N[i] contains image indices but D_0 N[i] = 0
            h = derivative(N[i])
            add(h, {k: v for k, v in N[i].items() if k in D.selected}, -1)
            r, l = project(h)
            z = N[i].copy()
            add(z, l, -1)
            if r:
                p = min(r)
                piv[p] = (
                    {k: v / r[p] for k, v in r.items()},
                    {k: v / r[p] for k, v in z.items()},
                )
            else:
                normals.append(z)
                xs.append(i)
        assert len(piv) == 106
        assert xs == [2, 3, 0, 4, 7, 8]
        self.piv = piv
        self.coeff = [{} for i in range(126)]
        for j, n in enumerate(normals):
            for k, v in n.items():
                self.coeff[k][X[j]] = v


def absolute():
    E, base, D, N = B.normal_model()
    b = Border()
    b.coeff = [{} for i in E]
    for j, n in enumerate(N):
        for k, a in n.items():
            b.coeff[k][X[j]] = a
    b.structure = {}
    order = {}
    for i, j in allpairs(range(len(E)), 2):
        raw = B.P.sparse_column(B.P.linearized(E[i], E[j]))
        if not raw:
            continue
        rem, lift = B.J.image_projection(raw, D)
        for t in rem:
            order.setdefault(t, len(order) + 126)
        row = {order[t]: v for t, v in rem.items()}
        row.update(lift)
        if i == j:
            row = {t: a / 2 for t, a in row.items()}
        b.structure[i, j] = row
    assert len(D) == 104 and len(order) == 1409
    for d in range(2, 10):
        b.step()
    assert [s["hilbert"] for s in b.steps] == [30, 49, 68, 83, 98, 113, 127, 140]
    assert len(b.selected) == 27
    jacobi_rows = {j: k for k, j in order.items()}
    return D, N, b, [jacobi_rows[t] for t in b.selected]


def cells(g, n=9):
    """Disjoint Stanley spaces of the monomial quotient."""
    if not g:
        yield (0,) * n, tuple(range(n))
        return
    if (0,) * n in g:
        return
    g = {
        m for m in g if not any(k != m and all(a <= b for a, b in zip(k, m)) for k in g)
    }
    last = max(m[-1] for m in g)
    for j in range(last + 1):
        smaller = {m[:-1] for m in g if m[-1] <= j}
        for e, ind in cells(smaller, n - 1):
            yield e + (j,), ind + ((n - 1,) if j == last else ())


def chart_length(polys, x, point, i, l):
    """Exact local length via finite quotient closure and Nakayama."""
    powers = [x[j] + point.get(j, 0) for j in range(9)]
    pivots = {}
    queue = []
    H = {1: 3, 3: 2, 0: 4, 8: 5}[i]

    def push(row):
        while row:
            m = min(row, key=key)
            if m not in pivots:
                c = row[m]
                pivots[m] = {k: a / c for k, a in row.items()}
                if deg(m) < H:
                    queue.append(pivots[m])
                return
            add(row, pivots[m], -row[m])

    for f in polys + [x[i] - point[i], l]:
        g = S.Poly(f.xreplace(dict(zip(x, powers))), *x)
        push(
            {
                sum(t * v for t, v in zip(m, X)): F(str(a))
                for m, a in g.terms()
                if a and sum(m) <= H
            }
        )
    for row in queue:
        for v in X:
            push({m + v: a for m, a in row.items() if deg(m) < H})
    degrees = Counter(deg(m) for m in pivots)
    hilbert = [int(S.binomial(8 + j, j)) - degrees[j] for j in range(H + 1)]
    assert hilbert[-1] == 0
    return hilbert


def cone_checks(b):
    x = S.symbols("x0:9")
    old = json.loads(B.CERTIFICATE.read_text())["minimal_initial_generators_by_degree"]
    hs = [S.sympify(f) for l in old.values() for f in l]
    extra = [
        x[0] ** 6 * x[4],
        x[0] ** 4 * x[6] * x[8] ** 3,
        x[0] ** 5 * x[6] * x[8] ** 2,
        x[0] ** 6 * x[6] * x[8],
        x[0] ** 7 * x[6] ** 2,
    ]
    for f in extra:
        assert S.groebner(hs, *x[::-1], domain=S.QQ).reduce(f)[1]
        hs.append(f)
    g = S.groebner(hs, *x[::-1], domain=S.QQ)

    def mon(m):
        return S.prod(v**a for v, a in zip(x, ds(m)))

    relations = [
        mon(m) - sum(S.Rational(str(c)) * mon(k) for k, c in row.items())
        for m, row in b.cone
    ]
    assert len(g) == len(relations) == 63 and set(g) == set(relations)
    data = list(cells([tuple(ds(m)) for m in b.front]))
    assert max(sum(e) for e, j in data if not j) == 6
    t = S.Symbol("t")
    numerator = S.expand(sum(t ** sum(e) * (1 - t) ** (2 - len(J)) for e, J in data))
    assert numerator == 1 + 7 * t + 13 * t**2 - 2 * t**3 - 4 * t**5 - t**8 - t**9
    record = Counter(
        (tuple(W[i] for i in J), sum(a * w for a, w in zip(e, W)))
        for e, J in data
        if J and (0 in [W[i] for i in J] or len(J) == 2)
    )
    assert record == {
        ((0,), v): a for v, a in zip(range(-3, 7), [3, 7, 9, 13, 10, 12, 7, 5, 1, 1])
    } | {
        ((4, 0), 4): 1,
        ((2, 0), 4): 1,
        ((1, -1), -4): 1,
        ((0, -1), -1): 1,
        ((0, -1), -2): 2,
        ((0, -1), -3): 4,
        ((0, -1), -4): 3,
    }
    charts = {}
    for name, pt, i, l in [
        ("L", {1: 1}, 1, x[6]),
        ("Q", {2: 2, 3: 1}, 3, x[6]),
        ("P", {0: 1}, 0, x[8]),
        ("negative", {8: 1}, 8, x[6] + x[0]),
    ]:
        values = [
            chart_length(hs, x, pt, i, l**n)
            for n in ([2, 3] if name in ["P", "L"] else [1])
        ]
        assert (
            list(map(sum, values))
            == {"L": [4, 5], "Q": [1], "P": [7, 8], "negative": [11]}[name]
        ), (name, values)
        charts[name] = values
    return dict(
        extra=list(map(str, extra)),
        reduced_lex_basis=sorted(map(str, relations)),
        hilbert_numerator=str(numerator),
        stanley_cell_count=len(data),
        fixed_weight_cells=sorted((list(c), s, r) for (c, s), r in record.items()),
        charts=charts,
    )


def compute():
    global X, W
    X = [1 << (i * 6) for i in range(9)]
    W = B.WEIGHTS
    D, N, b, rows = absolute()
    cone = cone_checks(b)
    X = X[:6]
    W = [2, 2, 1, 1, 0, -1]
    wt.cache_clear()
    generic = Border()
    generic.relative(D, N, b.structure)
    for _ in range(5):
        generic.step()
    assert [s["hilbert"] for s in generic.steps] == [12, 16, 17, 16, 14]
    weights = Counter(wt(m) for m in generic.basis)
    assert [weights[i] for i in range(7)] == [12, 10, 12, 7, 6, 1, 2]
    sources = [Path(__file__), Path(B.__file__), Path(B.J.__file__), B.CERTIFICATE]
    return dict(
        version="v0.64",
        date="2026-12-12",
        source_sha256={
            str(f.relative_to(ROOT)): sha256(f.read_bytes()).hexdigest()
            for f in sources
        },
        field="Q",
        absolute_steps=b.steps,
        normal_basis=[B.O.G.encode(n) for n in N],
        image_indices=D.selected,
        image_rows=sorted(D.pivots),
        minimal_residual_jacobi_rows=rows,
        cone=cone,
        relative_field="Q(a)",
        relative_steps=generic.steps,
        relative_weight_dimensions=sorted(weights.items()),
        relative_basis=list(map(ds, generic.basis)),
        scope="Full cone and minimal generators require the manuscript arguments.",
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(CERTIFICATE.read_text()), "certificate mismatch"
    print("PASS: bstar, nine-normal cone, 27 minimal Jacobi rows and Q(a) calculation.")
