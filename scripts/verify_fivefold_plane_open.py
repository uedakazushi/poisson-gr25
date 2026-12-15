#!/usr/bin/env python3
"""The two open character strata on plane 90."""
from argparse import ArgumentParser
from pathlib import Path
from verify_fivefold_plane_pivots import F,L
from verify_fivefold_plane_negative import pair as pp
from verify_fivefold_quartic_jumps import canonical,base
from flint import fmpz_mat
import verify_fivefold_plane_lie as C
from verify_fivefold_plane_ninety import PAIRS, X, CHARS, CASES, columns,field
from verify_fivefold_plane_pivots import point,raw,bracket2,span,lift,rank_section
from verify_fivefold_projective_planes import W
from verify_fivefold_nonvertical_e5 import at,evaluate,orbit
from itertools import combinations_with_replacement,combinations
from functools import lru_cache
import sympy as S, json
I=CASES[90][3]
def reduction():
 P=json.loads(C.DEST.read_text())['charts']
 graphs=C.get_graphs()
 for key,base,patch in C.allkeys():
    for i,g in enumerate(graphs.get(key,[])):
        if P[key]['graphs'][i]['tau']!=1:continue
        k,j,r=key[0],int(key[1]),int(base.split('_')[1])
        v=S.eye(4)[:,r]if k=='s'else C.flag(C.indices(k=='f')[r],k=='f')[:,2 if k=='h'else 3]
        if k=='s':
            for t in range(r):v[t]=S.Symbol(f'x0{t}')
        v=v.xreplace(g)
        if j==0 and ((v==S.eye(4)[:,1])or(v[3] and not v[2])):continue
        if j==3 and k!='s' and (v[2] and not v[3] and (v[0]or v[1])):continue
        yield key+'.'+str(i),base,j,g
@lru_cache(None)
def leftinverse():
 M=matrix()
 L=columns(M).jacobian([X[i]for i in I])
 rows=L.T.rref()[1]
 return L[list(rows),:].inv()*S.eye(50)[list(rows),:]
@lru_cache(None)
def zmatrix(j):
 p=CHARS[j];y=p.index(1);E=S.eye(5);t=E[:,y]
 B=t.row_join(S.Matrix.hstack(*(E[:,i]-p[i]*t for i in range(5)if i!=y)))
 return leftinverse()*S.kronecker_product(C.wedge(B.inv()).T,B[:,1:])
DEST=C.DEST.with_name("fivefold_plane_open.json")
@lru_cache(None)
def matrix():return field(I)
def data(base,j,g):
 _,test,E,D,vv=C.model(base)
 V=S.Matrix(list(D.row_join(E).T)).xreplace(g).applyfunc(S.cancel)
 sy=sorted(set(vv)-set(g),key=str)
 A=S.Matrix.hstack(*(S.SparseMatrix(40,40,r)*V for r in C.operators(j)[0]))
 if sy:A=A.row_join(V.jacobian(sy))
 bound=11-j+A.to_DM().rank()
 vals={x:S.Integer(7+11*i)for i,x in enumerate(sy)}
 assert all(t.xreplace(g).xreplace(vals)for t in test)
 h={i:z for i,f in zip(I,zmatrix(j)*V)if(z:=S.cancel(f))}
 assert sorted(set().union(*(v.free_symbols for v in h.values())),key=str)==sy
 return h,bound,vals

SPECIAL={"s1_1.0":[30943,-736510],"f1_18.1":[0,5,1],"f1_20.1":[0,12552,-349],"h0_11.0":[4,0,-21,0,0]}
SECTIONS={"s0_2.6":"bb5","f0_10.1":"x02","f0_3.0":"rr","f1_7.0":"rr"}
def linear_arc(k,h,vals,x):
 q={i:v.xreplace({t:s for t,s in vals.items()if t!=x}) for i,v in h.items()}
 if k=="s0_2.6":
    a=6*x/(x+36)
    r={20:a,33:-a,34:S.Rational(1,3),54:S.Rational(1,3),59:-144*a,
       60:a,63:(36*x+864)/(x+36),64:-S.Rational(1,3),65:-3*a,96:-a,97:-S.Rational(2,3),102:1}
 else:
    assert k=="f0_10.1"
    r={62:-1,63:S.Rational(1,29),92:-29,93:1}
 for u,v in ((q,r),(r,r)):
    out={}
    for i,f in u.items():
        for j,g in v.items():
            for l,c in pp(*sorted([i,j])).items():
                out[l]=out.get(l,0)+S.Rational(str(c))*f*g
    assert not any(S.cancel(f)for f in out.values())
 return {i:F(str(S.sympify(v).xreplace(vals)))for i,v in r.items()}

def persistence(J,b,t):
 A=span([])
 while A.add(b,len(A))[0]:
    rem,b=J.solve(bracket2(b,t))
    assert not rem
 return len(A)

def obstruction(J,bs):
 return span([J.solve(bracket2(u,v))[0]for u,v in combinations_with_replacement(bs,2)])
def special_length(J,bs):
 assert len(bs)==2
 u,v=S.symbols("u v")
 e={}
 for f,(a,b) in zip((u*u,2*u*v,v*v),combinations_with_replacement(bs,2)):
    for z,c in J.solve(bracket2(a,b))[0].items():
        e[z]=e.get(z,0)+f*S.Rational(str(c))
 assert len(obstruction(J,bs))==2 and S.groebner(list(e.values()),u,v,order="grevlex").is_zero_dimensional
 return 4
def first_order(J,r,shifts):
 assert {shifts[i] for i in r}=={2}
 D={1:r}
 m=max(shifts)//2
 for i in range(2,2*m+1):
    rhs={}
    for j in range(1,i):
        if j in D and i-j in D:L.accumulate(rhs,bracket2(D[j],D[i-j]),F(-1,2))
    rem,w=J.solve(rhs)
    if rem:return i
    if w:D[i]=w
 raise AssertionError

def examine(k,h,bound,vals):
 g,d,J,bs,sh,shifts,q=point(90,h)
 assert d==bound and g==14 and d in (14,15),(k,d,bound,g)
 info=dict(dimension=d,shifts=sh)
 if d==15:
    y=S.Symbol(SECTIONS[k])
    t={i:F(str(u))for i,v in h.items()if(u:=v.diff(y).xreplace(vals))}
    assert len(span(raw(q)+[t]))==15
    if k in ("s0_2.6","f0_10.1"):
        r=linear_arc(k,h,vals,y)
        assert len(span(raw(q)+[t,r]))==16
        return dict(info,status="family_arc"),None
    assert sh==[2] and len(obstruction(J,bs))==1
    assert all(not v.diff(y,2)for v in h.values())
    info["recurrence"]=persistence(J,bs[0],t)
    ell=2
 elif k=="s0_2.3":
    assert sh==[2]
    ell=first_order(J,bs[0],shifts)
 elif k=="s0_0.6":
    ell=special_length(J,bs)
 elif len(bs)<=2 and len(obstruction(J,bs))==len(bs)*(len(bs)+1)//2:
    ell=1+len(bs)
 else:
    choices=[SPECIAL[k]] if k in SPECIAL else S.eye(len(bs)).tolist()
    for vec in choices:
        r={}
        for u,c in zip(bs,vec):L.accumulate(r,u,F(int(c)))
        shift,={shifts[i]for i in r}
        if not shift:
            if bracket2(r,r):continue
            terms={1:r}
        else:terms=lift(J,r,shift,shifts)
        if not terms:continue
        assert len(span(raw(q)+[r]))==15
        return dict(info,status="orbit_arc",direction=list(map(int,vec)),degree=max(terms)),None
    raise AssertionError(k)
 ev=len(span(evaluate(orbit(at(q)))))
 out=dict(info,status="component",length=ell,evaluation=ev)
 return out,matrix().xreplace({X[i]:S.Rational(str(q.get(i,0)))for i in I})

def old():
 data=json.loads(C.DEST.with_name('fivefold_quartic_jumps.json').read_text())
 for k,f in [('3','open'),('11','open'),('13','open'),('7','xy')]:
    q={int(i):S.sympify(v)for i,v in data[k][f]['point'].items()}
    yield 'Q'+k,canonical(q)
def lr(A):
 D=S.Matrix([A[i,k]for i,k in PAIRS]).jacobian(base)
 return D
def swap(A):
 p=[2,1,0,4,3]
 return A[p,p].xreplace(dict(zip(base,[base[i]for i in p])))
def match(P,Q):
 D=lr(P);T=lr(Q)
 if set(D.todok())!=set(T.todok()):return False
 r=[];A=[]
 for (s,k),z in sorted(D.todok().items()):
    i,j=PAIRS[s]
    A.append([v[k]-v[i]-v[j]for v in [[1]*5,[2,0,-2,1,-1],[0,0,0,1,1]]])
    r.append(T[s,k]/z)
 H=fmpz_mat(A)
 M,U=H.hnf(transform=True)
 assert abs(U.det())==1 and U*H==M
 return all(S.prod(v**e for v,e in zip(r,row))==1 for row in U.tolist()[M.rank():])
def match1(P,Q):
 x,y,t,z,r=S.symbols('x y t z r')
 a,b,c,d,e=base
 U=S.Matrix([2*x*b,x*c,0,x*(e-a)+y*b,-x*b+y*c]).jacobian(base)
 E=sum((U**i/S.factorial(i) for i in range(1,5)),S.eye(5))
 assert U**5==S.zeros(5)
 A=S.diag(1,t,t**2,1/t,1)*E
 H=(A*P*A.T-r*Q.xreplace(dict(zip(base,A*S.Matrix(base)))))
 eq=[v.as_numer_denom()[0]for v in lr(H)if v]
 G=S.groebner(eq+[z*t*r-1],z,x,y,t,r,order='grevlex')
 return list(G)!=[1]

def theta2(j):
 m=j+3
 return {125:1,122:1,109:1,103:-2,2:3*m**2,17:-j*m,25:m,28:m,29:S.Rational(-3,2),30:m,32:4,51:-1,53:j+2,61:2*m,66:-3*m,67:3,69:1,83:j+1,89:-j,94:1}
from verify_intrinsic_orbit_action import pullback
from verify_fivefold_b_geometry import chart
from verify_fivefold_plane_ninety import columns
def transform():
 g=S.eye(5)
 g[3,0]=7;g[0,3]=-S.Rational(1,10);g[3,3]=S.Rational(3,10);g[1,4]=-S.Rational(1,20);g[2,4]=S.Rational(1,4)
 t=S.Symbol('t')
 y={14:-2,27:2,29:6-t/2,42:10,47:-4,91:2,116:S.Rational(1,2),118:S.Rational(5,2),121:-S.Rational(3,2),105:t}
 h=S.eye(5)
 h[1,1]=h[4,4]=0;h[1,4]=-1;h[4,1]=1
 for frame,q in [(g,theta2(4)),(h,y)]:
   z=chart(pullback(5,frame,q))
   p=columns(z).reshape(10,5).nullspace()[0]
   yield z,p
from verify_fivefold_plane_ninety import action,riccati,rows
def evrank(M):
 a,b,c,d,e=base
 lin=[S.Matrix(y)for y in [(2*b,c,0,e,0),(0,a,2*b,0,d),(2*a,b,0,d,0),(0,b,2*c,0,e),(0,0,0,a,b),(0,0,0,b,c),(0,0,0,d,e)]]
 bs=[riccati(*S.eye(3)[:,k])for k in range(3)]
 T=rows(M).jacobian(base)
 A=T.row_join(S.Matrix.hstack(*(rows(action(y,M))for y in lin+bs)))
 return len(A.to_DM().rref_den(method='FF')[2])
def compute():
    reps,report,dupes={},{},[]
    for k,b,j,g in reduction():
        if j>=2:continue
        info,z=examine(k,*data(b,j,g))
        report[k]=info
        if z is None:continue
        if info['dimension']==14:
            for u,p in reps.items():
                if u[:2]!=k[:2]:continue
                same=match1(z,p)if j else match(z,p)or match(z,swap(p))
                if same:dupes.append([u,k])
            reps[k]=z
    assert len(report)==54 and len(reps)==21
    assert dupes==[['s0_3_6.0','s0_3_6.1'],['s0_3_6.2','s0_3_6.3'],['f1_16.0','f1_23_1.0']]
    for k in ['s0_3_6.0','s0_3_6.2','f1_10.0','f0_4.1']:
        assert evrank(reps[k])==report[k]['evaluation']
    for n,P in old():
        if n=='Q7':
            assert lr(P).rank()==4
            p,=lr(P).nullspace()
            assert p[0]*p[2]-p[1]**2
        else:
            key={'Q3':'s0_0.3','Q11':'h0_8.2','Q13':'f0_16.0'}[n]
            assert match(reps[key],swap(P))
    z,t=transform()
    assert z[1]==S.Matrix([0,0,1,1,0])
    assert t[1]==S.Matrix([-S.Rational(1,4),0,0,0,1])
    for M,_ in (z,t):
        assert not any((lr(M)*S.Matrix(base)-rows(M)).applyfunc(S.expand))
    return dict(records=report,equalities=dupes)

if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--certificate",type=Path,default=DEST)
    a=parser.parse_args()
    assert __debug__
    data=compute()
    s=json.dumps(data,sort_keys=True,indent=2)+chr(10)
    if a.write:a.certificate.write_text(s)
    assert a.certificate.read_text()==s
    print("Verified 54 plane-90 families over characters 0,1.")
