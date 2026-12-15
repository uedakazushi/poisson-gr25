#!/usr/bin/env python3
"""Planes 84 and 88. Three binary quadratics and a Weyl translate."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sympy as S

import verify_fivefold_plane_diagonal as D
import verify_fivefold_plane_shear as R
from verify_fivefold_projective_planes import W, spans_plane
from verify_fivefold_plane_regular import X
from verify_fivefold_plane_negative import span
from verify_fivefold_nonvertical_e5 import F

from verify_intrinsic_orbit_action import lie_actions
from verify_fivefold_quintic_local import L
import verify_fivefold_qstar_capture as Q
from itertools import combinations_with_replacement

DEST = D.DEST.with_name("fivefold_plane_eightyfour.json")

import verify_fivefold_plane_pivots as P
from verify_fivefold_jump_sextics import tensor_matrix, FRAME, A, pfaffians
from verify_fivefold_nonvertical_e5 import at, orbit, evaluate

PIVOTS = {84:[7,11,21]}
FIXED = [
 {7:1,16:X[57],11:0},
 {7:0,16:X[57],66:0,11:1,17:X[61]},
 {7:0,16:X[57],66:0,11:0,17:X[61],67:0,21:1,25:X[28]},
]
GRAPHS = """
84,0,0;21,29,57;3=-2*x57,7=1,16=x57,24=x57,25=2*x21*x57,28=-2*x21*x57,35=4*x21*x57**2,66=4*x57**2
84,0,1;3,21,57;7=1,16=x57,24=x57,25=-x21*x3/2+x21*x57,28=x21*x3/2-x21*x57,35=x21*x3**2/4-x21*x3*x57+x21*x57**2,66=x3**2/4-x3*x57+x57**2
84,0,2;21,57,66;3=2*x57,7=1,16=x57,24=x57,29=-x21**2*x66/(4*x57),35=-x21*x66
84,0,4;21,25,57;3=-2*x57/3,7=1,16=x57,24=x57,28=-8*x21*x57/3+x25,29=(16*x21**2*x57**2-24*x21*x25*x57+9*x25**2)/(12*x57),35=16*x21*x57**2/9,66=16*x57**2/9
84,0,5;28,57,66;3=-2*x57/3,7=1,16=x57,24=x57,25=x28,29=3*x28**2/(4*x57)
84,0,6;21,25,29,57;7=1,16=x57,17=2*x21*x57-2*x25,24=-x57,28=-2*x21*x57+x25,35=x21*x57**2,66=x57**2,67=2*x21*x57**2-2*x25*x57
84,0,7;17,21,29,57;7=1,16=x57,24=4*x29*x57**2/x17**2,25=(x17*x21*x57+2*x29*x57)/x17,28=(-x17*x21*x57+2*x29*x57)/x17,35=x21*x57**2,66=x57**2,67=x17*x57
84,0,8;29,57,66;7=1,16=x57,24=-x57
84,0,10;21,28,29,66;7=1,24=(-x21**2*x66+x28**2)/x29,25=x28,35=-x21*x66
84,0,11;28,57,61;3=-2*x57/3,7=1,16=x57,17=5*x61,24=x57,25=x28,29=(3*x28**2+6*x28*x61-9*x61**2)/(4*x57),30=-2*x61,66=4*x57**2/9,67=8*x57*x61/3
84,0,12;3,57,61;7=1,16=x57,17=(-x3*x61-4*x57*x61)/x3,24=x57,25=-2*x57*x61/x3,28=-2*x57*x61/x3,29=4*x57*x61**2/x3**2,30=-2*x61,66=x3**2/4+x3*x57+x57**2,67=(-x3**2*x61-4*x3*x57*x61-4*x57**2*x61)/x3
84,0,13;29,57,61,66;3=-2*x57,7=1,16=x57,17=x61,24=x57,25=x61,28=x61,30=-2*x61
84,0,14;28,29,61;7=1,17=-2*x28-x61,25=x28,30=-2*x61
84,0,15;17,29,61;7=1,25=x61,28=x61,30=-2*x61
84,0,16;28,29,61,66;7=1,17=x61,24=(x28**2-x61**2)/x29,25=x28,30=-2*x61
84,1,0;21,25,29,61;11=1,17=x61,24=(4*x21**2*x61**2-4*x21*x25*x61+x25**2-x61**2)/x29,28=-4*x21*x61+x25,30=-2*x61,35=4*x21*x61**2,67=4*x61**2
84,1,1;21,28,29,67;11=1,24=(-x21**2*x67+x28**2)/x29,25=x28,35=-x21*x67
84,1,2;28,29,61,67;11=1,17=x61,24=(x28**2-x61**2)/x29,25=x28,30=-2*x61
84,1,3;29,57,61,67;3=-2*x57,11=1,16=x57,17=x61,24=x57,25=x61,28=x61,30=-2*x61
84,1,4;21,29,30,61;11=1,17=x61,25=-x21*x30/2+x21*x61-x61,28=x21*x30/2-x21*x61-x61,35=x21*x30**2/4-x21*x30*x61+x21*x61**2,67=x30**2/4-x30*x61+x61**2
84,1,5;21,29,30,61;11=1,17=x61,25=-x21*x30/2+x21*x61-x30/2,28=x21*x30/2-x21*x61-x30/2,35=x21*x30**2/4-x21*x30*x61+x21*x61**2,67=x30**2/4-x30*x61+x61**2
84,1,6;21,28,29,61;11=1,17=x61,25=x28,30=2*x61,35=(-x28**2-2*x28*x61-x61**2)/x21,67=(x28**2+2*x28*x61+x61**2)/x21**2
84,1,7;29,30,61,67;11=1,17=x61,25=-x61,28=-x61
84,1,8;29,30,61,67;11=1,17=x61,25=-x30/2,28=-x30/2
84,2,0;24,28,29;21=1,25=x28,35=x24*x29-x28**2
84,2,1;28,29,61;17=x61,21=1,25=x28,30=2*x61,35=-x28**2-2*x28*x61-x61**2
84,2,2;29,57,61;3=2*x57,16=x57,17=x61,21=1,24=x57,25=x61,28=x61,30=2*x61,35=4*x29*x57-4*x61**2
"""
def graphs():
    result = {}
    for row in GRAPHS.split():
        key,free,body = row.split(";")
        key = tuple(map(int,key.split(",")))
        h = {i:X[i] for i in map(int,free.split(","))}
        h.update(R.pairs(body))
        assert all(v for v in h.values()) and spans_plane(h)
        assert set().union(*(f.free_symbols for f in h.values())) == {
            X[i] for i,f in h.items() if f == X[i]
        }
        # After fixing the pivot, all graph coordinates have the expected
        # character for the torus followed by scalar renormalization.
        m = W[PIVOTS[key[0]][key[1]]]
        for i,v in h.items():
            for k in range(3):
                q = sum((W[j][k]-m[k])*X[j]*v.diff(X[j])
                        for j in h if X[j] in v.free_symbols)
                assert not S.cancel(q-(W[i][k]-m[k])*v)
        assert key not in result
        result[key] = h
    return result


def fmt(expressions):
    return ",".join(str(S.expand(f)).replace("**","^") for f in expressions) or "0"


def cover(n,k,rows):
    I = D.CASES[n][3]
    piv = PIVOTS[n]

    fixed = {i:S.sympify(v) for i,v in FIXED[k].items()}
    ids = [j for j in I if j not in fixed]
    eq = [f.xreplace({X[i]:v for i,v in fixed.items()}) for f in D.system(n)]
    mon = [fixed.get(i,X[i])*fixed.get(j,X[j]) for i,j in combinations(I,2) if spans_plane([i,j,piv[k]])]
    code = [
        f"ring r=0,({fmt(X[i] for i in ids)},u),dp;",
        "option(redSB);",
        f"ideal J=std(ideal({fmt(eq)}));",
        f"ideal K=ideal({fmt(mon)});",
    ]
    for key,h in rows.items():
        if key[:2] != (n,k):
            continue
        assert set(h) <= set(I) and all(h.get(i,0)==v.xreplace({X[j]:h.get(j,0) for j in I}) for i,v in fixed.items())
        cuts,den = [],set()
        for i in ids:
            f,g = S.cancel(X[i]-h.get(i,0)).as_numer_denom()
            if f:
                cuts.append(f)
            if g.free_symbols:
                den.add(g)
        d = S.prod(sorted(den,key=str))
        formula = fmt(cuts)
        body = (f"eliminate(ideal({formula},u*({fmt([d])})-1),u)" if den
                else f"ideal({formula})")
        name = f"H{key[2]}"
        code.append(f"ideal {name}=std({body});")
        code.append(f'if(size(reduce(J,{name}))>0){{"FAIL";}}')
        code.append(f"K=intersect(K,{name});")
    code += [
        "K=std(K);int j;int b;poly t;",
        "for(j=1;j<=size(K);j++){",
        "t=reduce(K[j],J);",
        "for(b=0;b<=8;b++){if(t==0){break;}t=reduce(t^2,J);}",
        '"SQUARE",b;',
        '}"DONE";quit;',
    ]
    p = subprocess.run(["Singular","-q"], input="\n".join(code)+"\n",
                       capture_output=True, text=True, check=True)
    out = [line.split() for line in (p.stdout+p.stderr).splitlines()
           if line and not line.startswith("//")]
    assert out[-1] == ["DONE"] and all(r[0]=="SQUARE" for r in out[:-1]), (n,k,out[:6])
    powers = [int(r[1]) for r in out[:-1]]
    assert all(j<=8 for j in powers), (n,k,powers)
    return powers


DESC = '6,10,13,14,15,20,23,27,33,34,36,41,42,47,48,54,56,60,63,64,65,70,91=6,102=-6,103:12,19,38,39,40,45,46,51,52,53,62,69,71,77,82,83,89,93,94,100,101,106:37,44,49,50,55,81,88,92,99,104,105,110,112,113,119,123:111,118,121,122,125'
ARCS = {(0,0):0,(0,11):0,(1,0):0}


def higher(h, full=False):
    I = D.CASES[84][3]
    c = S.Matrix([h.get(i,0) for i in I])
    t = S.diag(*c)*S.Matrix([W[i] for i in I])
    f,e,u = (lie_actions(5)[k].extract(I,I) for k in (2,12,6))
    assert e*f-f*e == S.diag(*(W[i][1] for i in I))
    assert f*u==u*f and e*u==u*e
    m = S.Matrix.hstack(t,f*c,e*c,u*c)
    if full:
        assert m.to_DM().rank()==6
    for row in m.to_DM().nullspace().to_Matrix().tolist():
        a,b,r,x,y,z = row
        if a or r or S.cancel(b*b+x*y):
            assert not any(S.cancel(v) for v in m*S.Matrix(row))
            return list(map(str,row))


def specialize(h, vals):
    sub = {X[i]:S.Integer(a) for i,a in vals.items()}
    q = {i:S.cancel(v.xreplace(sub)) for i,v in h.items()}
    return {i:f for i,f in q.items() if f}


def maximal(h):
    q = specialize(h,{21:1,25:0,57:3})
    higher(q,full=True)
    g,d,J,basis,degrees,shifts,z = P.point(84,q)
    assert len(J)==107
    assert g==d==14 and degrees==[1,1,1,1,2]
    # Weights 2 and 3 in the image-eliminated slice.
    low, high = basis[:4], basis[4]
    quad, cubic = {},{}
    for i,j in combinations_with_replacement(range(4),2):
        v = {}
        L.accumulate(v, P.bracket2(low[i],low[j]), F(-1,2) if i==j else F(-1))
        rem,w = J.solve(v)
        quad[i,j] = rem
        for k in range(4):
            m = tuple(sorted([i,j,k]))
            L.accumulate(cubic.setdefault(m,{}),P.bracket2(w,low[k]),F(1))
    rest = [J.solve(v)[0] for v in cubic.values()]
    rest.extend(J.solve(P.bracket2(u,high))[0] for u in low)
    assert len(span(quad.values()))==3 and len(span(rest))==24
    assert J.solve(P.bracket2(high, high))[0]
    # The top coordinate pair is identically zero on the exchanged chart.
    M = tensor_matrix(A.pullback(5,FRAME,q))
    assert M[1,2]==M[2,4]==0 and any(pfaffians(M))
    assert len(span(evaluate(orbit(at(q)))))==9
    # Use the unique common root and eliminate E and H.
    T = Q.linear(S.Matrix([[1,-M[0,1]/M[0,2]],[0,1]]),1)
    N = (T*M*T.T).applyfunc(S.factor)
    T = Q.shear(N[2,3]/N[0,2],-N[0,4]/N[0,2])
    N = (T*N*T.T).applyfunc(S.factor)
    b,c,d,e = S.symbols('b c d e')
    assert N[0,1]==N[1,2]==N[0,4]==N[2,3]==N[2,4]==0
    assert N[0,2]==(4*c-1)*(4*c+1) and N[1,4]==(4*c+1)**2
    M = S.Matrix([N[1,3],N[3,4],N[0,3]]).jacobian([b,e,d])
    assert M[:2,2]==S.zeros(2,1)
    assert set().union(*(f.free_symbols for f in M[:2,:]),M[2,2].free_symbols)<={c}
    assert not S.cancel(M.det()-16*(4*c+1)*(28*c-1)/(4*c-1)**2)
    return dict(status="component", point=P.encode(q), degrees=degrees,
                basis=[P.encode(v) for v in basis], ranks=[14,len(J),9],
                obstruction_ranks=[3,24,1], length=13)


def check():
    assert D.CASES[84][2]==(1,0,-1,2)
    assert D.CASES[88][2]==(1,1,-1,4)
    assert len(D.CASES[88][3])==10
    for i in D.CASES[88][3]:
        p=A.pullback(5,FRAME,{i:S.Integer(1)})
        assert p and all(sum(W[j])==-4 for j in p)
    rows=graphs()
    powers=[cover(84,k,rows) for k in range(3)]
    assert all(max(v)<=1 for v in powers)
    outcomes={}
    for (_,k,j),h in rows.items():
        key = (k,j)
        print("Checking", key,flush=True)
        y=higher(h)
        if y:
            assert key not in ARCS and key not in [(0,4),(0,6)]
            data=dict(status="higher",lie=y)
        else:
            r=P.rank_section(h)
            if key in ARCS:
                g,d,J,basis,degs,shifts,z=P.point(84,h)
                idx=ARCS[key]
                assert r==g==d==13
                arc=P.lift(J,basis[idx],degs[idx],shifts)
                assert arc and arc[1]==basis[idx]
                curve={0:z}|arc
                for i in range(1,2*max(curve)+1):
                    out={}
                    for a in curve:
                        if i-a in curve:
                            L.accumulate(out,P.bracket2(curve[a],curve[i-a]),F(1))
                    assert not out
                data=dict(status="open_arc",sample=P.encode(z),
                          arc={str(i):P.encode(v) for i,v in arc.items()})
            elif key==(0,4):
                assert r==14
                data=maximal(h)
            else:
                assert key==(0,6) and r==15
                q=specialize(h,{21:1,29:1,57:1})
                arc=R.transverse(q,DESC)
                assert P.rank_section(q)==15 and P.rank_section(q,arc[0])==16
                data=dict(status="family_arc",section=P.encode(q),
                          arc=[P.encode(v) for v in arc])
        outcomes[fmt(key)]=data
    assert Counter(v["status"] for v in outcomes.values())=={
        "component":1,"open_arc":3,"higher":22,"family_arc":1}
    return dict(powers=powers,graphs=outcomes)


def main():
    cli=ArgumentParser()
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--certificate",type=Path,default=DEST)
    args=cli.parse_args()
    data=json.dumps(check(),indent=2,sort_keys=True)+"\n"
    if args.write:
        args.certificate.write_text(data)
    assert args.certificate.read_text()==data
    print("Verified planes 84,88. One new component, length 13.")


if __name__=="__main__":
    main()
