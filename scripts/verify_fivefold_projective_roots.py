#!/usr/bin/env python3
"""Weight lines with a root in their centralizer on Y5.

For every such line store the exact Jacobi equations and a binary form
basis or the nilpotent shear matrix. Check rank two by explicit rational
points and certify the exceptional three-doublet exclusion by ideal
membership over QQ. No primary decomposition is needed.
"""

from argparse import ArgumentParser
from itertools import product
import json
from pathlib import Path

import sympy as S

import verify_intrinsic_orbit_action as A
from verify_fivefold_projective_lines import L, W, direc, lines, actions as weyl_actions
from verify_fivefold_nonvertical_e5 import at, bracket

CERTIFICATE = (
    Path(__file__).resolve().parents[1] / "certificates/fivefold_projective_roots.json"
)

# The pair means the sum of the two Euler basis elements.
WITNESS = {
    0: (3, 12),
    1: (5, 14),
    2: (6, 15),
    3: (8, 10),
    4: (14, 36),
    6: (13, 18),
    7: (17, 29),
    10: (2, 24),
    13: (11, 30),
    15: (18, 59),
    34: (3, 59),
    45: (1, 11),
    50: (3, 7),
    60: (8, 76),
    78: (0, 1),
    80: (1, 31),
    105: (1, 7),
}
BINARY = {
    0: (4, 2, 2, 2, 0, 0),
    1: (3, 3, 1, 1, 1),
    2: (3, 1, 1, 1, 1, 1),
    4: (3, 1, 1, 1, 1),
    13: (2, 2, 0, 0, 0),
    15: (3, 1, 1),
    35: (1, 1, 1),
    45: (3, 1),
    50: (2, 0, 0, 0),
    60: (2, 0, 0),
    80: (1, 1),
    81: (2,),
    102: (2,),
    128: (1,),
    138: (1,),
    146: (1,),
    154: (1,),
}
# Column of the 5 by 5 shear e_{2c}.
SHEAR = {3: 4, 6: 1, 7: 3, 10: 0, 34: 1, 78: 3, 105: 4, 148: 1, 151: 0, 155: 4}


def unit(i, j):
    return S.eye(5)[:, i] * S.eye(5)[j, :]


def restriction(I, X):
    D = A.lie_action(5, X)
    assert all(i in I for (i, j) in D.todok() if j in I)
    return S.Matrix(D[I, I])


def entries(M, I):
    return [[I[i], I[j], str(c)] for (i, j), c in sorted(M.todok().items())]


def vec(x, I):
    return [[I[i], str(c)] for i, c in enumerate(x) if c]


def preserving_weyl(line):
    data = []
    for reverse, a, b in product((0, 1), (1, -1), (1, -1)):
        target = [
            (a * i, b * j, k) if not reverse else (b * j, a * i, k) for i, j, k in line
        ]
        if sorted(target) == list(line):
            data.append([reverse, a, b])
    return data


def binary(j, d, I):
    if d == (0, 1, 0):
        root = unit(1, 4)
    else:
        assert d == (1, -1, 0)
        root = unit(0, 1) - unit(4, 3)
    # Pullback reverses multiplication, so the transposed root raises weight.
    e, f = restriction(I, root.T), restriction(I, root)
    h = restriction(I, root * root.T - root.T * root)
    assert e * f - f * e == h and h * e - e * h == 2 * e and h * f - f * h == -2 * f
    result, columns = [], []
    for m in reversed(range(5)):
        for high in e.col_join(h - m * S.eye(len(I))).nullspace():
            block = [high]
            for k in range(1, m + 1):
                x = f * block[-1] / (m - k + 1)
                assert e * x == k * block[-1] and h * x == (m - 2 * k) * x
                block.append(x)
            assert not any(f * block[-1])
            columns.extend(block)
            result.append(dict(degree=m, columns=[vec(x, I) for x in block]))
    assert tuple(z["degree"] for z in result) == BINARY[j]
    assert len(columns) == len(I) and S.Matrix.hstack(*columns).det()
    return [h, e, f], dict(binary_forms=result)


def additive(j, d, I):
    D = restriction(I, S.diag(d[0], d[1], d[2], -d[0], -d[1]))
    N = restriction(I, unit(2, SHEAR[j]))
    assert any(N) and not any(N**4)
    assert D * N - N * D in (2 * N, -2 * N)
    return [D, N], dict(
        shear_column=SHEAR[j],
        action=entries(N, I),
        ranks=[(N**k).rank() for k in range(4)],
    )


def test_point(j, I, jacobi, actions):
    pair = WITNESS[j]
    assert set(pair) <= set(I) and W[pair[0]] != W[pair[1]]
    z = S.Matrix([int(i in pair) for i in I])
    point = at({i: 1 for i in pair})
    assert not bracket(point, point)
    assert not any(f.subs({S.Symbol(f"x{i}"): c for i, c in zip(I, z)}) for f in jacobi)
    tangent = S.Matrix.hstack(z, *(m * z for m in actions))
    nz = [k for k in range(tangent.cols) if any(tangent[:, k])]
    assert nz[:2] == [0, 1]
    assert len(nz) in (tangent.cols - 1, tangent.cols)
    assert tangent.rank() == len(nz)
    cols = tangent[:, nz]
    rows = list(cols.T.rref()[1])
    det = cols[rows, :].det()
    assert det
    return dict(
        point=list(pair),
        nonzero_columns=nz,
        rows=[I[i] for i in rows],
        determinant=str(det),
    )


def exclude(j, I, jacobi, actions):
    if j == 35:
        assert I == [43, 73, 75, 80, 87, 98]
        x = S.symbols("x43 x73 x75 x80 x87 x98")
        a, b, c, d, e, f = x
        mat = S.Matrix([[a, b, c], [f, d, -e]])
        # The two rows correspond to the same multiplicity coordinates.
        for k, op in enumerate(actions):
            z = op * S.Matrix(x)
            out = S.Matrix([[z[0], z[1], z[2]], [z[5], z[3], -z[4]]])
            assert (
                out
                == [
                    S.diag(1, -1),
                    S.Matrix([[0, 1], [0, 0]]),
                    S.Matrix([[0, 0], [1, 0]]),
                ][k]
                * mat
            )
        basis = S.groebner(jacobi, *x, domain=S.QQ)
        minors = [a * d - b * f, -a * e - c * f, -b * e - c * d]
        assert all(basis.reduce(h**2)[1] == 0 for h in minors)
        return dict(excluded="rank at most one", squared_minors=list(map(str, minors)))
    assert not jacobi
    if j in BINARY:
        assert BINARY[j] in ((1,), (2,))
        return dict(excluded="single binary form of degree at most two")
    assert len(I) == 2 and actions[1].rank() == 1
    return dict(excluded="two weights with nonzero shear")


def compute():
    data = {}
    signed = weyl_actions()
    for j, (line, I) in enumerate(lines()):
        d = direc(*line[:2])
        if L.orbit(d) not in [(1, 0, 0), (1, 1, 0), (1, 0, 1)]:
            continue
        jacobi = L.jacobi(I)
        weyl = preserving_weyl(line)
        actions, report = binary(j, d, I) if j in BINARY else additive(j, d, I)
        assert len(weyl) == (2 if j in BINARY else 1) * (
            2 if j in (4, 7, 10, 35, 81) else 1
        )
        transports = [
            [g[i] for i in I] for g in signed if sorted(abs(g[i]) - 1 for i in I) == I
        ]
        assert len(transports) == len(weyl)
        if j in WITNESS:
            result = test_point(j, I, jacobi, actions)
        else:
            result = exclude(j, I, jacobi, actions)
        data[str(j)] = dict(
            weights=list(map(list, line)),
            indices=I,
            direction=list(d),
            jacobi=list(map(str, jacobi)),
            weyl=weyl,
            transports=transports,
            **report,
            **result,
        )
    assert set(map(int, data)) == set(BINARY) | set(SHEAR)
    assert len(data) == 27 and len(WITNESS) == 17
    for group, total, present in [(BINARY, 62, 38), (SHEAR, 72, 48)]:
        assert sum(8 // len(data[str(j)]["weyl"]) for j in group) == total
        assert (
            sum(8 // len(data[str(j)]["weyl"]) for j in group if j in WITNESS)
            == present
        )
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
        assert data == json.loads(CERTIFICATE.read_text())
    print("PASS: 27 lines with roots in the centralizer, 17 of exact torus rank two")
