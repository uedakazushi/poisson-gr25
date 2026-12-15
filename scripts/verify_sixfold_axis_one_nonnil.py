"""Exclude nonnilpotent D with trace(D^2)=0 and repeated spectrum."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sympy as S
from verify_sixfold_axis_one_regular import E2, E3, X, U, action, addw, e2, matrix, pairs, run, sch, sections, skew, wt
from verify_sixfold_axis_one_resonance import templates

DEST = Path(__file__).resolve().parents[1] / 'certificates/sixfold_axis_one_nonnil.json'


def build():
    def primitive(i, j, k):
        return e2((i, j, k, k, 1), (i, k, k, j, 1), (i, j, j, j, -1)) / 2

    Y = sum((e2((0, j, j, 1, 2), (j, j, 0, 1, 1)) for j in range(4)), S.zeros(120, 1))
    B = sections() + [primitive(0, 1, k) for k in (2, 3)] + [Y] + [primitive(1, 0, k) for k in (2, 3)]
    W = [wt(E2[next(iter(x.todok()))[0]]) for x in B]
    assert S.Matrix.hstack(*B).rank() == len(B) == 56
    assert all(wt(E2[i]) == W[k] for k, v in enumerate(B) for i, _ in v.todok())
    R = defaultdict(list)
    for i, j in combinations_with_replacement(range(len(B)), 2):
        R[addw(W[i], W[j])].append((i, j))
    C = matrix(E3, action)
    A = {}
    for u, t in R.items():
        F = C * matrix(t, lambda pair: sch(B[pair[0]], B[pair[1]]), E3)
        M, piv = F.to_DM().rref()
        A[u] = t, M.to_Matrix()[:len(piv), :]
    return templates(A)


def check(T, epsilon):
    t, a, b, c, n, m, l1, l2 = S.symbols('t a b c n m l1 l2')
    d = [1, 1, -1 + t, -1 - t]
    h = skew([a, b, -a-b, c, a-c, b+c]) + S.Matrix(4, 4, lambda i, j: d[i] - d[j])
    assert h * S.ones(4, 1) == 4 * S.Matrix(d)
    y = [h[i, j] for i, j in pairs] + list(U) + list(X[9:]) + [n, m, S.Integer(epsilon), l1, l2]
    names = sorted(set.union(*(q.free_symbols for q in y)), key=str)
    cond = ['t^2+2']
    f = [str(S.expand(q)).replace(' ', '').replace('**', '^') for q in y]
    for row in T:
        items = [f'({c})*({f[i]})*({f[j]})' for i, j, c in row if y[i] and y[j]]
        if items:
            cond.append('+'.join(items))
    code = 'ring rz=0,(' + ','.join(map(str, names)) + '),dp;\nideal I=' + ','.join(cond) + ';\n'
    result = run(code + 'option(redSB);ideal K=slimgb(I);dim(K);size(K);K[1];\n')
    assert result == ['-1', '1', '1']
    return dict(epsilon=epsilon, variables=len(names), generators=len(cond), reduced_basis=[1])


def main():
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    T = build()
    data = dict(jacobi_rows=len(T), cases=[check(T, i) for i in (0, 1)])
    body = json.dumps(data, indent=2, sort_keys=True) + '\n'
    if args.write:
        DEST.write_text(body)
    assert DEST.read_text() == body
    print('OK', data)


if __name__ == '__main__':
    main()
