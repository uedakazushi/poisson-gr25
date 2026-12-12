#!/usr/bin/env python3
"""Six hyperplanes in the full positive qstar model over F_31.

Do not infer the dimension of the relative germ from this linear section
alone. See the local bounds in verify_fivefold_qstar_six_rays.py.
"""

from argparse import ArgumentParser
from pathlib import Path
from math import prod
import json
import random

import flint
import verify_fivefold_qstar_section as S

Q, W, D, P = S.Q, S.W, S.D, S.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / "certificates" / "fivefold_qstar_six_section.json"
FORMS = {
    3: {17: 9, 0: 2, 5: 13, 13: 13},
    9: {17: 21, 0: 5, 5: 3, 13: 15},
    7: {8: 27, 19: 21, 20: 12, 4: 18, 12: 29, 2: 3},
    16: {8: 13, 19: 1, 20: 8, 4: 26, 12: 19, 2: 22},
    15: {10: 21, 1: 18, 21: 29, 11: 4, 18: 20, 14: 16},
    6: {10: 30, 1: 10, 21: 5, 11: 27, 18: 10, 14: 29},
}
INDS = [i for i in range(29) if i not in FORMS]


def lift(row):
    """Substitution in all 29 coordinates, with no scaling of the y's."""
    assert not row.keys() & FORMS.keys()
    x = [row.get(i, 0) for i in range(29)]
    for i, coeff in FORMS.items():
        assert all(j in INDS and j < 22 and (W[i] - W[j]) % 3 == 0 for j in coeff)
        x[i] = sum(c * x[j] for j, c in coeff.items())
    return [z % P for z in x]


# A,B,C,D,E followed by the four pure pencils in their usual order.
POINTS = [
    lift(row)
    for row in (
        {17: 1, 5: 1, 0: -11},
        {17: 1, 0: -4, 22: -1},
        {5: 1, 0: 9},
        {12: 1, 4: 13, 2: -14, 26: 2},
        {21: 1, 18: 5, 11: 8, 1: 7, 27: 21},
    )
] + S.POINTS[:4]


def curve(t):
    return lift({0: 1, 24: t, 22: 21 * (1 - 13 * t)})


def reconstruct():
    source, model = Q.reconstruct()
    old = json.loads(Q.CERTIFICATE.read_text())
    assert all(source[k] == old[k] for k in source)
    return model


def cut(model):
    ctx = flint.nmod_mpoly_ctx.get(Q.NAMES, modulus=P)
    forms = list(ctx.gens())
    for i, row in FORMS.items():
        forms[i] = sum(a * forms[j] for j, a in row.items())
    fs = []
    for d in range(2, 6):
        for f in model["equations"][d]:
            p = ctx.from_dict({m: S.residue(a) for m, a in f.to_dict().items()})
            values = p.compose(*forms).to_dict()
            chars = {sum(w * int(e) for w, e in zip(W, m)) % 3 for m in values}
            assert len(chars) == 1
            assert all(
                sum(a * b for a, b in zip(D, m)) == d and all(not m[i] for i in FORMS)
                for m in values
            )
            g = {
                sum(int(m[i]) << (4 * j) for j, i in enumerate(INDS)): int(a)
                for m, a in values.items()
            }
            assert len(g) == len(values)
            fs.append((d, chars.pop(), g))
    assert len(fs) == 137
    return S.Quot(3, [W[i] % 3 for i in INDS], [D[i] for i in INDS], fs)


def supported(q, t):
    """Restrict to coordinates with auxiliary character t times weight."""
    ix = [i for i, w in enumerate(q.w) if (w - t * q.d[i]) % 3 == 0]
    mask = sum(15 << (4 * i) for i in ix)
    forms = []
    for h, _, g in q.fs:
        b = {
            sum(((m >> (4 * i)) & 15) << (4 * j) for j, i in enumerate(ix)): v
            for m, v in g.items()
            if m & mask == m
        }
        if b:
            forms.append((h, 0, b))
    inds = [INDS[i] for i in ix]
    return S.Quot(1, [0] * len(ix), [D[i] for i in inds], forms), inds


def wmons(inds, h):
    if h == 0:
        yield ()
        return
    for j, i in enumerate(inds):
        if D[i] <= h:
            for m in wmons(inds[j:], h - D[i]):
                yield (i,) + m


def fixed_checks(q):
    data = []
    for t, idx in enumerate(([0, 1, 2, 5, 6, 8], [3], [4])):
        sub, inds = supported(q, t)
        points = [POINTS[i] for i in idx]
        if not t:
            points += [curve(i) for i in range(5)] + [POINTS[7]]
        for x in points:
            assert all(not x[i] or i in inds for i in INDS)
            for _, _, g in sub.fs:
                assert (
                    sum(
                        v
                        * prod(
                            pow(x[i], (m >> (4 * j)) & 15, P)
                            for j, i in enumerate(inds)
                        )
                        for m, v in g.items()
                    )
                    % P
                    == 0
                )
        # At x0 = 1, y2 = t, the equations have degree <= 2 in t.
        # Three evaluations suffice for the entire curve.
        hmax = 8 if t == 0 else 6
        sizes = []
        for h in range(1, hmax + 1):
            sub.step(h, 0)
            sizes.append(len(sub.data[h, 0][0]))
        assert sizes[-1] == (11 if t == 0 else 1)
        ranks = []
        for h in [hmax - 2, hmax]:
            M = flint.nmod_mat(
                [[prod(x[i] for i in m) % P for m in wmons(inds, h)] for x in points], P
            )
            ranks.append(M.rank())
        assert ranks == ([10, 11] if t == 0 else [1, 1])
        data.append(
            dict(character=t, coordinates=inds, spanning=sizes, evaluations=ranks)
        )
    return data


def select(extras, width):
    # Every pair gives a genuine ideal relation. The selection saves memory.
    assert len(extras) == 70296 and width == 6372
    random.Random(23).shuffle(extras)
    return extras[: width + 1200]


def reductions(q):
    """All border reductions plus the pure two-coordinate tests."""
    import numpy as np

    N, I, A = q.data[7, 1]
    values = dict(zip(N, np.eye(len(N), dtype=S.DTYPE)))
    values.update({m: A[i] for m, i in I.items()})
    for j, v in enumerate(q.var):
        b, index, red = q.data[7 - q.d[j], (1 - q.w[j]) % 3]
        rows = np.stack([values[m + v] for m in b])
        nz = np.flatnonzero(rows.any(axis=1))
        tab = S.res(S.dot(red[:, nz], rows[nz, :]))
        for m, i in index.items():
            if m + v in values:
                assert np.array_equal(values[m + v], tab[i])
            else:
                values[m + v] = tab[i]
    assert len(values) == 65095
    tests = {}
    for i in range(16):
        for j in range(i + 1, 23):
            if (q.w[i] * q.d[j] - q.w[j]) % 3 == 0:
                continue
            ms = []
            for k in range(1, 1 + 6 // q.d[j]):
                a = 7 - k * q.d[j]
                if (a * q.w[i] + k * q.w[j]) % 3 != 1:
                    continue
                m = a * q.var[i] + k * q.var[j]
                ms.append(m)
                if m in values:
                    continue
                # Only pure x monomials can still be missing.
                assert q.d[j] == 1
                u = i if a >= 2 else j
                shift = 2 * q.var[u]
                b, index, red = q.data[5, (1 - 2 * q.w[u]) % 3]
                rows = np.stack([values[t + shift] for t in b])
                row = red[index[m - shift]]
                values[m] = S.res(S.dot(row[None, :], rows))[0]
            assert ms
            tests[(1 << i) + (1 << j)] = ms
    return values, tests


def support(m):
    return sum(1 << i for i in range(23) if m & (15 << (4 * i)))


def close_support(q):
    """Geometric zeros only. Support implications are not ideal rewrites."""
    import numpy as np

    values, tests = reductions(q)
    N = q.data[7, 1][0]
    K = np.eye(len(N), dtype=S.DTYPE)
    nonzero = [(support(m), a) for m, a in values.items() if a.any()]
    table = []
    for _ in range(22):
        excluded = {
            s
            for s, ms in tests.items()
            if any(not S.res(S.dot(values[m][None, :], K)).any() for m in ms)
        }
        zeros = [v for s, v in nonzero if any(s & b == b for b in excluded)]
        M = flint.nmod_mat(np.stack(zeros).astype(int).tolist(), P)
        T, r = M.nullspace()
        table.append([len(excluded), len(zeros), len(N) - r])
        if K.shape[1] == r:
            break
        assert r < K.shape[1]
        K = np.array(T.tolist(), dtype=np.int32).astype(S.DTYPE)[:, :r]
    assert r == 1
    x = POINTS[3]
    evals = [
        prod(pow(x[j], (m >> (4 * i)) & 15, P) for i, j in enumerate(INDS)) % P
        for m in N
    ]
    assert any(evals)
    assert not (M * flint.nmod_mat([[v] for v in evals], P)).rank()
    assert all(
        any(not S.res(S.dot(values[m][None, :], K)).any() for m in ms)
        for ms in tests.values()
    )
    return dict(
        test_pairs=len(tests),
        normal_monomials=N,
        values_at_D=evals,
        support_steps=table,
        computed_monomials=len(values),
    )


def compute():
    q = cut(reconstruct())
    checks = fixed_checks(q)
    for h in range(1, 7):
        for r in range(3):
            q.step(h, r)
            print(h, r, q.records[-1]["remaining"], flush=True)
        for r in range(3):
            q.data.pop((h - 2, r), None)
    q.step(7, 1, select_extras=select)
    assert q.records[-1]["remaining"] == 22
    data = close_support(q)
    return dict(
        prime=P,
        forms=FORMS,
        points=POINTS,
        blocks=q.records,
        fixed=checks,
        reduction=data,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.loads(json.dumps(compute()))
    if args.write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: six hyperplanes over F_31, one curve and eight isolated points.")
