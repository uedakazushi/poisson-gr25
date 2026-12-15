#!/usr/bin/env python3
"""Exhaust S_(2,2,1)-fixed Poisson tensors on Gr(2,5), set-theoretically."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import json
import subprocess

import sympy as S

from verify_sixfold_torus_multiroot import (
    act, lin, rank, raw, terms, w, linearized,
)


HERE = Path(__file__).resolve().parent
DEST = ((HERE.parent / "certificates") if HERE.name == "scripts" else HERE) / "sixfold_221_exhaustion.json"
VARS = [f"{i}{j}" for i in "ahcbkd" for j in range(4)] + [
    f"{i}{j}" for j in range(9) for i in "xy"
] + ["s", "r"]
PAIR = list(combinations(range(4), 2))
D = [
    ("0132", 1, 0, 1), ("0213", 1, -1, 0), ("0231", 1, -1, 0),
    ("0312", 0, 1, 1), ("1023", 1, -2, 2), ("1023", 1, 0, 3),
    ("1203", 0, 1, 3), ("1203", 2, -1, 2),
    ("1302", 1, -1, 0), ("2013", 1, -1, 0),
]


def basis():
    def top(i, j):
        return [w(i, i+1, t, t) for t in (i, i+1)] + [
            lin([w(i, i+1, t, t) for t in (j, j+1)], [1, 1]),
            lin([w(i, t, t, i+1) for t in (j, j+1)], [1, 1]),
        ]

    def lower(i, v, order):
        for _ in range(order):
            v = [act(i+1, i, q) for q in v]
        return [lin([q], [-1]) for q in v] if order == 2 else v

    def adjoint(i, j):
        v = top(i, j)
        return sum((lower(i, v, e) for e in range(3)), [])

    xy = [w(0, 1, 2, 3), w(0, 3, 2, 1)]
    v = adjoint(0, 2) + adjoint(2, 0)
    for e, f in product(range(3), repeat=2):
        v += lower(2, lower(0, xy, e), f)
    pairs = list(product((0, 1), (2, 3)))
    v += [lin([w(i, i, j, j) for i, j in pairs], [1]*4),
          lin([w(i, j, j, i) for i, j in pairs], [1]*4)]
    assert len(v) == rank(v) == len(VARS) == 44
    # Check both adjoint actions on all 44 columns, including signs in the
    # tensor product and the two invariant lines.
    for i in (0, 2):
        for down in (True, False):
            cols = [act(i+int(down), i+int(not down), q) for q in v]
            M, pivots = S.Matrix(terms(v+cols)).rref()
            assert pivots == tuple(range(44))
            M = M[:44, 44:]
            expected = S.zeros(44)
            triples = [[6*i+j+4*t for t in range(3)] for j in range(4)]
            triples += [[24+j+(6 if i == 0 else 2)*t for t in range(3)]
                        for j in ([0,1,2,3,4,5] if i == 0 else [0,1,6,7,12,13])]
            for p, q, r in triples:
                if down:
                    expected[q,p], expected[r,q] = 1, -1
                else:
                    expected[p,q], expected[q,r] = 2, -2
            assert M == expected
    return v


def jacobi(v):
    J, n = raw(v).rref()
    assert n == 152
    mon = [(1 if i == j else 2, VARS[i]+"*"+VARS[j])
           for i, j in combinations_with_replacement(range(44), 2)]
    out = []
    for i in range(n):
        row = [f"({J[i,j]})*{coef}*{m}" for j,(coef,m) in enumerate(mon) if J[i,j]]
        assert all("*s*" not in h and not h.endswith("*s") for h in row)
        out.append("+".join(row))
    return ",".join(out)


def minors(u, v):
    assert len(u) == len(v)
    return [f"({u[i]}*{v[j]}-{v[i]}*{u[j]})" for i, j in combinations(range(len(u)), 2)]


def rows(word, j):
    return [f"{z}{j}" for z in word]


def charts():
    # The ordered variables eliminated here are defined in reverse order.
    def diffs(a, b):
        changes = {}
        for group, pos in (("ahc", a), ("bkd", b)):
            for m in group:
                t = ("+t" if m == "k" else "+1") if m == pos else ""
                changes[m+"0"] = m+"1"+t
        return changes

    def zeros(group, index, keep=""):
        return {z+str(j):"0" for z in group if z != keep for j in index}

    v = [i+str(j) for j in (0,2,6,8) for i in "xy"]
    targets = [f"{p}*{q}" for p,q in combinations(v,2) if p[-1] != q[-1]]
    yield "HH", diffs("h", "k"), [
        *zeros("acbd",[1,2,3]), *zeros("xy",[1,3,5,7]), "t^2-1", *targets,
    ]
    for m in ("b","0"):
        yield "H"+m, diffs("h",m), ["1"]

    # Step 1. Exclude nonparallel A3 or B3 (including a nonzero vector
    # when the corresponding difference vanishes).
    def normalize(z, j):
        target = {"a":("1","0","0"),"h":("0","1","0"),"c":(None,"0","1")}[z]
        return {key:value for key, value in zip(rows("ahc",j),target) if value is not None}

    for a,b in product(("a","0"),("b","0")):
        for label in ("h","a" if a=="0" else "c"):
            yield a+b+"_"+label+"3", diffs(a,b) | normalize(label,3), ["1"]

    # Step 2. A nonzero nilpotent difference controls all four columns.
    def step1(a,b):
        return diffs(a,b) | zeros("ahc",[3],a) | zeros("bkd",[3],b)

    for b, j, label in product(("b","0"), (1,2), ("c","h")):
        yield "a"+b+"_"+label+str(j), step1("a",b) | normalize(label,j), ["1"]

    # Step 3. Read off the residual support or rank conditions.
    yield "ab", step1("a","b") | zeros("hckd",[1,2]), [
        "r", *zeros("xy",[2,4,5,6,7,8]),
    ]
    minor_b = minors(rows("bkd",1), rows("bkd",2))
    edge = [z for j in (1,2) for m in "xy"
            for z in minors(rows("bkd",j),[m+str(i) for i in range(3)])]
    yield "a0", step1("a","0") | zeros("hc",[1,2]), [
        "r", *zeros("xy",range(3,9)), *minor_b, *edge,
    ]

    def row(q,i):
        return [q+str(3*i+j) for j in range(3)]

    def col(q,i):
        return [q+str(i+3*j) for j in range(3)]

    def ortho(a,b):
        return '(' + '+'.join(x+'*'+y for x,y in zip(a,reversed(b))) + ')'

    reduced = step1("0","0") | {"r":"0"}
    yield "00", step1("0","0"), [
        "r", *minor_b, *minors(rows("ahc",1), rows("ahc",2)),
        *minors([f"x{i}" for i in range(9)],[f"y{i}" for i in range(9)]),
        *(f for q in "xy" for i,j in combinations(range(3),2)
          for f in minors(row(q,i),row(q,j))),
        *(ortho(z("y",i), z("y",j)) for z in (row,col)
          for i,j in combinations_with_replacement(range(3),2)),
    ]
    for k, targets in [
        (0, [*zeros("cd",[1,2]), "(h1+k2)", "(h2+k1)"]),
        (1, list(zeros("chbd",[1,2]))),
        (4, list(zeros("acbd",[1,2]))),
    ]:
        keep = ["x"+str(k)] + (["y0"] if k == 0 else [])
        changes = reduced | {z:"0" for z in zeros("xy",range(9)) if z not in keep}
        yield "00_"+str(k), changes, [z+"*"+y for z in keep for y in targets]


def verify_charts(quadrics):
    out = {}
    commands = ["option(redSB);"]
    for tag, changes, targets in charts():
        free = [v for v in VARS if v not in changes and v != "s"] + (["t"] if tag=="HH" else [])
        out[tag] = dict(changes=changes,targets=targets,variables=len(free))
        commands += [
            f"ring rg=0,({','.join(free)}),dp;",
            *(f"poly {v}={z};" for v,z in reversed(list(changes.items()))),
            f"ideal J={quadrics};",
            "ideal K=slimgb(J);",
            f'ideal Q={",".join(targets)};',
            f'"CASE {tag}";size(K);dim(K);',
            "int i;poly p; for(i=1;i<=size(Q);i++){p=reduce(Q[i],K);"
            'if(p!=0){if(reduce(p^2,K)!=0){"FAIL";i;quit;} "square";i;}}',
            "kill i; kill rg;",
        ]
    commands += ['"DONE";quit;']
    proc = subprocess.run(["Singular","-q"],input="\n".join(commands),text=True,
                          capture_output=True,check=True)
    log = proc.stdout + proc.stderr
    assert "DONE" in log and not any(m in log for m in ("?", "error", "halt", "FAIL")), log[-1600:]
    logs = [s.strip() for s in log.splitlines() if s.strip() and not s.startswith("//")]
    for tag in out:
        assert logs.pop(0) == "CASE "+tag
        out[tag]["basis_size"] = int(logs.pop(0))
        out[tag]["dimension"] = int(logs.pop(0))
        squares = []
        while logs[0] == "square":
            logs.pop(0)
            squares.append(int(logs.pop(0))-1)
        out[tag]["squares"] = squares
    assert logs == ["DONE"]
    return out


def sign(word):
    return S.Matrix([1 if word.index(str(i)) < word.index(str(j)) else -1 for i,j in PAIR])


def words(vertices):
    from itertools import permutations

    tor = [w(i,i,j,j) for i,j in PAIR]
    roots = [w(i,j,j,i) for i,j in PAIR]
    diag = [vertices[i] for i in [4,5,6,7,16,17,18,19,32,33,42,43]]
    mat, piv = S.Matrix(terms(diag + tor + roots)).rref()
    assert piv == tuple(range(12))
    for i, j in [(0,6),(4,11)]:
        assert mat[i,12:] - mat[i+1,12:] == S.eye(12)[j,:]
    # Restrict to one nonzero weight alpha+beta, all others following by W_L.
    cols = [linearized(z,k) for k in vertices[24:26] for z in tor + roots]
    mat, piv = S.Matrix(terms(cols)).rref()
    mat = mat[:len(piv),:]
    u,v = S.symbols("u v")
    t = S.Matrix(S.symbols("t0:6"))
    out = {}
    for p in permutations("0123"):
        word = "".join(p)
        if word > word[::-1]:
            continue
        coeff = t.col_join(sign(word))
        J = (u*mat[:,:12]+v*mat[:,12:])*coeff
        lines = [(x,y,d) for z,x,y,d in D if z == word]
        targets = []
        detail = []
        if not lines:
            targets += [u,v]
        elif len(lines) == 1:
            a,b,_ = lines[0]
            targets += [u*b-v*a]
            amps = [u/a if a else v/b]
        else:
            assert len(lines)==2
            amps = S.Matrix([[a,b] for a,b,_ in lines]).T.inv()*S.Matrix([u,v])
            targets += [amps[0]*amps[1]]
        for j, (a,b,d) in enumerate(lines):
            C = J.subs({u:a, v:b})
            M, piv = C.jacobian(list(t)).row_join(C.subs(dict.fromkeys(t,0))).rref()
            assert len(piv)==3 and max(piv)<6
            eq = list(M[:3,:]*t.col_join(S.Matrix([1])))
            targets += [amps[j]*q for q in eq]
            # Change to the order (0,2,1,3,4) of the D table.
            ref, x, y = [("0123",1,-1),("0231",1,0),("2013",1,-2),("2013",1,0)][d]
            z = word.translate(str.maketrans("0123","0213"))
            assert any(
                ref.translate(str.maketrans("0123",s)) in (z,z[::-1])
                and ((x*b-y*a) if j in (0,3) else (x*a-y*b))==0
                for j,s in enumerate(["0123","1023","0132","1032"])
            )
            detail.append(dict(line=[a,b],D=d,cartan=list(map(str,eq))))
        def gb(g):
            return S.groebner(list(g),u,v,*t,domain=S.QQ,order="grevlex")
        assert gb(J)==gb(targets),word
        out[word]=detail
    assert len(out)==12 and sum(map(len,out.values()))==10
    return out


def compute():
    v = basis()
    j = jacobi(v)
    return dict(variables=VARS,jacobi_rank=152,jacobi_sha256=sha256(j.encode()).hexdigest(),
                words=words(v),charts=verify_charts(j))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--certificate",default=DEST,type=Path)
    args = cli.parse_args()
    payload = json.dumps(compute(),sort_keys=True,indent=2)+"\n"
    if args.write:
        args.certificate.write_text(payload)
    assert args.certificate.read_text()==payload
    print("Verified the S221 exhaustion, semisimple slices and all ten nonzero standard sectors.")
