#!/usr/bin/env python3
"""Exact flag charts of the three Lie types on plane 90."""
from argparse import ArgumentParser
from verify_fivefold_plane_ninety import DEST as BASE
from itertools import combinations, permutations
from functools import lru_cache
import sympy as S
import json,sys,subprocess
from pathlib import Path
DEST=BASE.with_name("fivefold_plane_lie.json")
N=json.loads(BASE.read_text())["90"]
constraints=S.Matrix(N["constraints"])
def wedge(X):
 return S.Matrix([[X[i,k]*X[j,l]-X[i,l]*X[j,k]for k,l in combinations(range(X.cols),2)]for i,j in combinations(range(X.rows),2)])
@lru_cache(None)
def lin(j):
 p=N['characters'][j]['character']
 y=p.index(1)
 E=S.eye(5)
 t0=E[:,y]
 B=t0.row_join(S.Matrix.hstack(*(E[:,k]-p[k]*t0 for k in range(5) if k!=y)))
 T=constraints*S.kronecker_product(wedge(B.inv()).T,B[:,1:])
 T=T.rref()[0]
 return T[:T.rank(),:]
def forms(j,z):
 L=lin(j)
 R=L[:,16:]*S.Matrix(list(z.T))
 D=list(S.symbols('d0:16'))
 pivot=L[:,:16].rref()[1]
 G=S.Matrix([0 if i in pivot else v for i,v in enumerate(D)])
 F=R+L[:,:16]*G
 for i,k in enumerate(pivot):G[k]=-F[i]
 D=G.reshape(4,4).T
 return D,list(F[len(pivot):,:])
def flag(idx,fil=False):
 F=S.eye(4)[:,idx]
 for i in range(0,4):
   for j in range(i+1,4):
    if not fil and i==2 and j==3:continue
    if idx[j]<idx[i]:
      F[idx[j],i]=S.Symbol(f'x{i}{j}')
 return F[:,::-1] if fil else F[:,[3,2,0,1]]
def make(j,idx,fil=False):
 F=flag(idx,fil)
 B=F.inv()
 Q=S.zeros(4,6)
 Q[2,0]=1
 if fil:
    Q[3,0]=s=S.Symbol('ss')
    Q[3,1]=r=S.Symbol('rr')
 E=F*Q*wedge(B)
 D,eq=forms(j,E)
 A=B*D*F
 if fil:
    a,b=A[0,0],A[1,1]
    eq += [A[k,l]for k,l in combinations(range(4),2)]+[A[2,2]-a-b,A[3,3]-2*a-b,A[3,2]-r*A[2,1]+s*a]
    test=[r,a,b,3*a+b,a+2*b]
 else:
    eq += list(A[:2,2:])+ [A[3,2],A[2,2]-A[0,0]-A[1,1]]
    U=A[:2,:2]
    h=A[3,3]
    test=[U.det(),h,(U+U.trace()*S.eye(2)).det(),(U+h*S.eye(2)).det()]
 return [g for f in eq if(g:=S.expand(f))],[S.expand(g)for g in test],E,D
def indices(fil):
 return [list(idx) for idx in permutations(range(4))if fil or idx[2]<idx[3]]
def prepare(j,i,fil):
 idx=indices(fil)[i]
 eq,te,E,D=make(j,idx,fil)
 vv=sorted(set().union(*(f.free_symbols for f in [*eq,*te,*D,*E])),key=str)
 return eq,te,E,D,vv


def simple(j,i):
 I=[k for k in range(4) if k!=i]+[i]
 F=S.eye(4)[:,I];c=S.Matrix(1,3,S.symbols('cc0:3'))
 for k in range(i):F[k,3]=S.Symbol(f'x0{k}')
 F[:,:3]+=F[:,3]*c
 b0,b1,b2,b3,b4,b5=S.symbols("bb0:6")
 B=S.Matrix([[b0,b1,b2],[b1,b3,b4],[b2,b4,b5]])
 w,v,u=S.symbols('ww vv uu')
 W=S.Matrix([[0,w,v],[-w,0,u],[-v,-u,0]])
 Q=S.zeros(4,6)
 Q[:3,0]=B[:,2];Q[:3,1]=-B[:,1];Q[:3,3]=B[:,0]
 D=S.diag(B*W,S.eye(1))
 R=F.inv()
 E=F*Q*wedge(R)
 D=F*D*R
 eq=[x for y in lin(j)*S.Matrix(list(D.row_join(E).T))if(x:=S.expand(y))]
 te=[B.det()]
 vv=sorted(set().union(*(f.free_symbols for f in [*eq,*te,*D,*E])),key=str)
 return eq,te,E,D,vv


def tor(rr,n):
 if not rr or n==0:yield {};return
 a,x=rr[0];rest=rr[1:]
 for d in tor(rest,n):yield {a:0}|d
 for d in tor([r for r in rest if r[1]!=x],n-1):yield {a:1}|d
def patches(name):
 if name=="h3_7":return [{"x01":0,"x02":i}for i in range(2)]
 if name in ("h3_11","f3_23"):return [{"x01":0,"x02":0}]
 if name=="f1_23":return [{"x02":0,"x23":i}for i in range(2)]
 if name=="f2_23":return [{"x01":0,"x02":0}]
 if name=="f3_15":return [{"x01":0,"x03":i}for i in range(2)]
 if name=="f3_14":return [{"x01":0,"x02":i}for i in range(2)]
 if name=='f2_21':return [{'x02':0,'x03':0}]
 if name=='f0_23':return list(tor([('x01',1),('x23',1),('x12',2),('x13',3),('x02',4),('x03',5)],2))
 if name=='s0_3':return list(tor([('x02',1),('x00',2),('x01',3)],2))
 if name=='s1_3':return [{'x01':0,'x02':i}for i in (0,1)]
 if name=='s2_3':return [{'x00':0,'x01':0,'x02':i}for i in (0,1)]
 if name=='s3_2':return [{'x01':i,'x00':j}for i,j in [(0,0),(0,1),(1,0)]]
 return [{}]

# The first two fields give the normalized chart and a local row identifier.
GRAPHS="""
f0_1 0 ss=0;x23=0;d10=2*d5/3;d15=d5/3
f0_10 0 ss=0;x02=0;x12=0;x13=0;d10=d5/3;d15=2*d5/3
f0_10 1 ss=0;x12=0;d10=x02/2 - x13**2/2;d5=-x02;d15=-x02/2 + x13**2/2
f0_11 0 ss=0;x03=0;x12=0;x13=0;d10=d5/3;d15=2*d5/3
f0_16 0 ss=0;x02=0;x03=0;x12=0;x13=0;d10=5*d5;d15=4*d5
f0_17 0 d15=0;ss=0;x02=0;x12=0;x13=0;x23=0;rr=-2*x03;d10=-d5 + x03
f0_17 1 ss=0;x02=0;x03=0;x12=0;x13=0;x23=0;d15=-rr;d10=-d5 - 2*rr
f0_17 2 d10=0;x02=0;x03=0;x12=0;x13=0;x23=0;d15=-rr;d5=-2*rr
f0_17 3 d15=0;ss=0;x12=0;x13=0;x23=0;d10=2*x03;d5=-x03;rr=-2*x03
f0_17 4 ss=0;x03=0;x12=0;x13=0;x23=0;d10=-5*rr/4;d15=-rr;d5=-3*rr/4
f0_2 0 ss=0;x12=0;d10=2*d5;d15=d5
f0_22 0 d15=0;x01=0;x02=0;x03=0;x12=0;x13=0;d10=-rr;d5=rr
f0_22 1 x03=0;x13=0;d10=-3*x12/x01;d15=-3*x12/(2*x01);d5=3*x12/(4*x01);rr=3*x12/(4*x01);x02=2*x01*x12/3;ss=3/(4*x01)
f0_22 2 ss=0;x01=0;x03=0;x12=0;x13=0;d10=-rr;d15=-5*rr/4;d5=-rr/4
f0_22 3 ss=0;x01=0;x02=0;x03=0;x12=0;x13=0;d10=-rr;d15=d5 - rr
f0_22 4 d10=0;d5=0;ss=0;x01=0;x12=0;x13=0;d15=2*x03;rr=-2*x03
f0_22 5 d10=0;ss=0;x01=0;x02=0;x12=0;x13=0;rr=-2*x03;d15=d5 + 2*x03
f0_23_0 0 ss=0;x01=0;x02=0;x03=0;x12=0;x13=0;x23=0;d10=4*d5/3;d15=5*d5/3
f0_23_20 0 x03=0;x13=0;x23=0;d10=-9/2;d15=-9;d5=-27/4;rr=-9/4;ss=-7/4;x01=1;x02=-2;x12=1
f0_3 0 ss=0;x13=0;d10=2*d5;d15=d5
f0_4 0 ss=0;x12=0;x13=0;d15=1/2;d10=1/2 - d5
f0_4 1 x12=0;x13=0;d10=-1/2;d15=1/2;d5=1
f0_4 2 ss=0;x12=0;d10=-1/2;d15=1/2;d5=1
f0_6 0 ss=0;x01=0;d10=d5/5;d15=2*d5/5
f0_8 0 ss=0;x02=0;x12=0;d10=1/2;d15=d5 - 1/2
f0_8 1 d5=0;x02=0;x12=0;d10=1/2;d15=-1/2
f0_8 2 d5=0;ss=0;x12=0;d10=1/2;d15=-1/2
f1_10 0 x02=0;x13=0;d10=2/3;d12=2*x12/3;d15=4;d13=-2*ss/3 - 4*x12**2/9
f1_11 0 x12=0;d10=2*d15;ss=x23;d12=(-3*d15 - x03**2*x23 + 1)/x03;rr=-2/x03;x13=(-x03**2*x23 - 1)/x03;d13=(2*d15*x03**2*x23 - d15 - x03**2*x23 + 1)/x03**2
f1_11 1 x03=0;x12=0;d10=2;d12=2*x13;d15=-4;d13=rr**2/6 - 2*x13**2/3 + 6*x23;ss=-rr**2/12 + rr*x13/3 - x13**2/3 + x23
f1_16 0 ss=0;x03=0;x12=0;d10=4*d15/3;d12=x13**2;d13=2*d15*x13/3;rr=-2;x02=x13
f1_18 0 d12=0;ss=0;x01=0;x03=0;d13=2*d10*x02;d15=-1;rr=-1/2
f1_18 1 ss=0;x03=0;d10=-1;d12=-x01;d13=-2*x02;d15=-1;rr=-1/2
f1_20 0 x03=0;d10=-d12*x12/3;d15=x12**2;rr=x12**3/2;ss=x12**2/2;d13=(-2*d12*x01*x12**2 - 3*d12)/(3*x12);x02=-3/x12
f1_20 1 x03=0;d10=x12**2;d12=x02*x12**2;d15=x12**2;rr=x12**3/2;ss=x12**2/2;d13=2*x01*x12**2 - x02*x12
f1_23_1 0 x02=0;rr=-2;ss=-1;x01=1;x03=-1;x12=1;x13=2;x23=1;d10=4*d15/3 + 7/3;d12=2 - d15;d13=d15/3 + 4/3
f1_5 0 ss=0;x12=0;x23=0;d10=2*d15;d12=x13;d13=2*d15*x13;rr=-2
f1_7 0 x01=0;x23=0;d10=(3*d12*rr + d12)/(3*ss);d15=(6*d12*rr + 2*d12)/(3*ss)
f2_10 0 d14=0;d7=0;x02=0;x12=0;x13=0;d10=d5/4 - 1/2;d13=-d5*ss/4 + ss/2;d15=3*d5/4 + 1/2
f2_10 1 d14=0;d7=0;x02=0;x13=0;d10=2;d15=8;d5=10;d13=-d11*x12 - 2*ss
f2_10 2 d14=0;d7=0;x13=0;d5=-d11*x02;x12=-ss*x02;d10=d11*x02/2 - 1/2;d13=d11*ss*x02/2 + ss/2;d15=-d11*x02/2 + 1/2
f2_11 0 d14=0;d7=0;x03=0;x12=0;d10=2;rr=2*x13;ss=x23;d15=d5/2 + 1;d13=d11*x13 - d5*x23/2 + x23
f2_11 1 d14=0;d7=0;x03=0;x12=0;d10=2;d15=4;d5=6;rr=2*x13;d13=d11*x13 - 2*ss
f2_4 0 d11=0;d14=0;d7=0;ss=0;x13=0;d10=-d5/2;d13=-d5*x12/2;d15=d5/2
f2_7 0 d14=0;d7=0;x01=0;x23=0;d10=d5/4;d11=-d5*ss/4;d15=d5/2
f3_0 0 d6=0;ss=0;rr=1/2;d10=-d15 + d5
f3_0 1 d6=0;d9=0;ss=0;d10=-d15 + d5
f3_12 0 d15=2/x02**2;d6=-2/x02**3;d9=6/x02;rr=4/x02**3;x01=x02**2/2;d10=(d5*x02**2 + 8)/x02**2;ss=-4/x02**2
f3_12 1 d15=8/(3*x02**2);d6=-2/x02**3;d9=22/(3*x02);rr=4/x02**3;x01=x02**2/4;d10=(3*d5*x02**2 + 28)/(3*x02**2);ss=-5/x02**2
f3_14_0 0 d9=0;ss=0;x01=0;x02=0;x12=0;rr=1/2;d10=d15 + d5
f3_14_0 1 d9=0;x01=0;x02=0;x12=0;d15=1/2;rr=1/2;d10=d5 + 1/2
f3_14_1 0 x02=1;x01=0;ss=-x12;rr=4;d9=-5*x12/3;d6=4*x12/3;d15=-16/3;d10=d5-7
f3_14_1 1 d6=0;d9=0;ss=0;x01=0;x12=0;d15=-1;rr=1/2;x02=1;d10=d5 - 1
f3_15_0 0 d9=0;x01=0;x03=0;x13=0;d10=3*d5/2 + 3*rr*x23/2 - 1/2;d12=-2*rr*x23**2 + x23;d15=d5/2 - rr*x23/2 + 1/2;d13=(d5*ss - 4*d6*rr*x23 + 2*d6 + 5*rr*ss*x23 - ss)/(2*rr)
f3_2 0 d6=0;d15=-2/3;d9=-2*x12/3;rr=x12**3/16;ss=x12**2/16;d10=d5 - 2/3
f3_6 0 d6=0;d15=4/(3*x01**3);d9=-28/(3*x01**2);ss=-1/x01;d10=(3*d5*x01**3 - 8)/(3*x01**3);rr=-4/x01**3
f3_8 0 d6=0;d15=-x02;d9=6*x02**2;rr=-4*x02**3;ss=4*x02;x12=-2*x02**2;d10=d5 + 2*x02
f3_8 1 d6=0;d15=-4*x02/3;d9=23*x02**2/3;rr=-4*x02**3;ss=5*x02;x12=-x02**2;d10=d5 + 7*x02/3
h0_0 0 d10=3*d15 - d5
h0_10 0 x01=0;x02=0;x03=0;x12=0;d10=d15 - d5/3
h0_11 0 x02=0;x03=0;x12=0;x13=0;d10=2*d5;d15=2*d5
h0_11 1 x01=0;x02=0;x03=0;x12=0;x13=0;d10=3*d15/2 - d5
h0_11 2 d15=0;x01=0;x02=0;x03=0;x13=0;d10=-d5
h0_11 3 x01=0;x02=0;x03=0;x12=0;d10=d5;d15=4*d5/3
h0_2 0 x12=0;x13=0;d10=2*d15
h0_2 1 x13=0;d10=2*d5;d15=d5
h0_3 0 x01=0;d10=-d15 + d5
h0_3 1 d10=d5/2;d15=d5/2
h0_4 0 x02=0;x12=0;d10=d15/2
h0_4 1 x02=0;d10=d5/3;d15=2*d5/3
h0_6 0 x01=0;x02=0;d10=d15 + d5
h0_7 0 x01=0;x02=0;x12=0;d10=d15 - d5 + 1
h0_7 1 x02=0;x12=0;d10=d5 + 1/2;d15=2*d5 - 1/2
h0_7 2 x01=0;x12=0;d15=1/2;d10=3/2 - d5
h0_7 3 x12=0;d10=1;d15=1/2;d5=1/2
h0_8 0 d10=0;x02=0;x03=0;x12=0;d15=d5 + x13
h0_8 1 x02=0;x03=0;x12=0;x13=0;d10=2*d15 - 2*d5
h0_8 2 x02=0;x03=0;x13=0;d10=4*d5;d15=3*d5
h0_9 0 x01=0;x02=0;x03=0;d10=d15 - d5
h0_9 1 x02=0;x03=0;d10=3/2 - 2*d5;d15=3/2 - d5
h0_9 2 x01=0;x03=0;d10=1/2;d15=d5 + 1/2
h0_9 3 x03=0;d10=1/2;d15=1;d5=1/2
h1_0 0 d12=0;d10=d15/2
h1_1 0 d12=0;x12=0;d10=2*d15
h1_10 0 x03=0;x12=0;d12=d10*x02;d15=4;d13=2*d10*x01 + d10*x02**2/3 - 2*x01 - 2*x02**2/3
h1_3 0 d10=d12*x01/3;d15=2*d12*x01/3
h1_3 1 x01=0;d10=2*d15/3
h1_5 0 x02=x13;d10=2*d15 + 3*x13**2;d12=(-3*d15 - x13**2)/x13;x12=-1/x13
h1_5 1 x02=0;x13=0;d10=d15/2;d12=-d15*x12/2
h2_0 0 d11=0;d7=0;d15=d5/2
h2_10 0 d14=0;x02=0;x03=0;x12=0;d13=d15*x01 - d5*x01 + d7*x01**2;d10=d15 - d5/2 + d7*x01/2 - 1
h2_10 1 d14=0;d7=0;x03=0;x12=0;d10=2;d15=d5/2 + 3;d13=-d11*x02 - d5*x01/2 + 3*x01
h2_11 0 x01=0;x02=0;x13=0;d14=x12;x03=x12;d10=2*d15 - 2*d5 + 3*d7*x12;d13=d15*x12 - d5*x12 + d7*x12**2
h2_11 1 x01=0;x02=0;d14=x12;x03=x12;d13=d5*x12/2 - 3*d7*x12**2/2;d15=3*d5/2 - 5*d7*x12/2;d10=d5 - 2*d7*x12 + x13
h2_3 0 d7=0;d14=2*d15*x01 - d5*x01;d10=d11*x01 - d15 + d5
h2_5 0 d14=0;d7=0;x02=0;x12=0;x13=0;d10=d15/2
h2_5 1 d14=0;d7=0;x02=0;x13=0;d10=d5/3;d15=2*d5/3
h3_1 0 d6=0;d9=0;x12=0;d10=-d15 + d5
h3_3 0 d6=0;d9=0;x01=0;d10=-d15 + d5
h3_4 0 d6=0;d9=0;x02=0;x12=0;d10=d15 + d5 + 1
h3_4 1 d6=0;x12=0;d15=-1/2;d9=2*x02;d10=d5 + 1/2
h3_4 2 d6=0;d9=0;x02=0;d10=d5;d15=-1
h3_5 0 d5=0;d6=0;d9=0;x02=0;d12=d10*x12 + d15*x12 - x12*x13;d14=-d10*x13 + d15*x13 - x13**2
h3_6 0 d6=0;d9=0;x01=0;x02=0;d10=d15 + d5
h3_6 1 d6=0;d9=0;x02=0;d15=-2;d10=d5 - 2
h3_6 2 d6=0;x01=0;d15=-1;d9=-x02;d10=d5 - 1
h3_7_0 0 d9=0;x01=0;x02=0;d10=d5 - 2*d6*x12 + x12;d15=-2*d6*x12 + x12
h3_7_0 1 d9=0;x01=0;x02=0;x12=0;d10=d15/2 + d5
h3_8 0 d9=0;x02=0;x03=0;d10=3*d5/2 - 3*x12/2;d12=d15*x12 - d5*x12/2 + 3*x12**2/2;d13=d15*x13 - d5*x13 - 2*d6*x12 + 2*x12*x13
h3_8 1 x02=0;d10=-d6*x03;d5=x12;d9=-x03*x12;d12=d15*x12 - d6*x03*x12 - x03*x12*x13 + x12**2;d13=d14*x03 + d15*x13 + d6*x03*x13 - 2*d6*x12 - x03*x13**2 + x12*x13
s0_0 0 bb1=0;bb2=0;bb4=0;cc1=0;cc2=0;uu=0;vv=0;ww=0;bb3=-cc0;bb5=-1
s0_0 1 bb2=0;bb3=0;bb4=0;cc0=0;cc2=0;uu=0;vv=0;ww=0;bb1=-2*cc1;bb5=-1
s0_0 2 bb1=0;bb2=0;bb5=0;cc1=0;cc2=0;vv=0;ww=0;bb3=1/(4*uu**2);bb4=-1/(4*uu);cc0=-1/(4*uu**2)
s0_0 3 bb1=0;bb4=0;bb5=0;cc1=0;cc2=0;uu=0;ww=0;bb0=1/(6*vv**2);bb3=-2*cc0/3;bb2=-1/(3*vv)
s0_0 4 bb0=0;bb2=0;bb3=0;bb4=0;cc0=0;cc2=0;uu=0;vv=0;bb1=(bb5 + 1)/ww;cc1=(bb5 + 1)/(2*bb5*ww)
s0_0 5 bb0=0;bb2=0;bb3=0;bb4=0;cc0=0;uu=0;vv=0;bb1=3/ww;bb5=2;cc1=3/(4*ww)
s0_0 6 bb3=0;bb4=0;cc0=0;cc2=0;vv=0;bb0=-2*uu**2/(3*ww**2);bb1=1/(3*ww);bb2=-2*uu/(3*ww);bb5=-2/3;cc1=-1/(4*ww)
s0_1 0 bb1=0;bb2=0;bb4=0;cc1=0;cc2=0;uu=0;vv=0;ww=0;x00=0;bb3=1;bb5=cc0
s0_1 1 bb1=0;bb4=0;bb5=0;cc0=0;cc1=0;uu=0;vv=0;ww=0;x00=0;bb2=2*cc2;bb3=1
s0_1 2 bb1=0;bb2=0;bb3=0;cc1=0;cc2=0;vv=0;ww=0;x00=0;bb4=1/(4*uu);bb5=-1/(4*uu**2);cc0=-1/(4*uu**2)
s0_1 3 bb0=0;bb1=0;bb4=0;bb5=0;cc0=0;cc1=0;uu=0;ww=0;x00=0;bb2=(1 - bb3)/vv;cc2=(1 - bb3)/(2*bb3*vv)
s0_1 4 bb0=0;bb1=0;bb4=0;bb5=0;cc0=0;uu=0;ww=0;x00=0;bb2=3/vv;bb3=-2;cc2=-3/(4*vv)
s0_1 5 bb4=0;bb5=0;cc0=0;cc1=0;ww=0;x00=0;bb0=2*uu**2/(3*vv**2);bb1=-2*uu/(3*vv);bb2=1/(3*vv);bb3=2/3;cc2=1/(4*vv)
s0_1 6 bb2=0;bb3=0;bb4=0;cc1=0;cc2=0;uu=0;vv=0;x00=0;bb0=-1/(6*ww**2);bb5=2*cc0/3;bb1=-1/(3*ww)
s0_1 7 bb1=0;bb2=0;bb4=0;cc1=0;cc2=0;uu=0;vv=0;ww=0;bb3=-1/2;bb5=-1/(2*x00);cc0=-1/(2*x00)
s0_2 0 bb0=0;bb3=0;bb4=0;cc1=0;cc2=0;uu=0;vv=0;x00=0;x01=0;bb5=-ww;cc0=ww;bb1=-2/ww
s0_2 1 bb3=0;bb4=0;vv=0;x01=0;bb0=-128*uu**2*x00/3;bb1=-8*x00/3;bb2=16*uu;bb5=-2/(3*x00);cc0=1/x00;cc2=8*uu;cc1=16*uu**2/x00;ww=5/(8*x00)
s0_2 2 bb3=0;bb4=0;uu=0;vv=0;x01=0;bb0=-2*cc2**2*x00/9;bb1=-3*x00/2;bb2=cc2;bb5=-1/x00;cc0=2/x00;cc1=2*cc2**2/(9*x00);ww=1/x00
s0_2 3 bb2=0;bb3=0;bb4=0;cc2=0;uu=0;vv=0;x01=0;bb0=-cc1*x00**2;bb1=-3*x00;bb5=8/x00;cc0=-4/x00;ww=1/x00
s0_2 4 x01=0;vv=0;uu=0;cc2=0;cc1=0;bb4=0;bb3=0;bb2=0;bb0=0;bb5=(1+bb1*ww)*cc0;x00=(bb1*cc0-2*bb1*ww-2)/(2*(1+bb1*ww)*cc0)
s0_2 5 bb0=0;bb4=0;bb5=0;cc0=0;cc1=0;cc2=0;uu=0;ww=0;x00=0;bb1=x01/vv**2;bb3=2*x01;bb2=2/vv
s0_2 6 bb0=0;bb2=0;bb4=0;cc1=0;cc2=0;uu=0;vv=0;cc0=-2*ww;bb3=-2*bb5*x01/ww;bb1=(-bb5 - 2*ww)/(2*ww**2);x00=(bb5 + ww)/(bb5*ww)
s0_3_0 0 bb0=0;bb2=0;bb3=0;cc0=0;cc2=0;uu=0;vv=0;x00=0;x01=0;x02=0;bb5=ww;cc1=ww;bb1=2/ww
s0_3_0 1 bb0=0;bb2=0;bb3=0;bb4=0;cc0=0;cc2=0;uu=0;vv=0;x00=0;x01=0;x02=0;bb5=(2*bb1**2*ww**2 - 4*bb1*ww + 2)/bb1;cc1=(2*bb1*ww - 2)/bb1
s0_3_1 0 bb0=0;bb2=0;bb4=0;cc2=0;uu=0;vv=0;x00=0;x02=0;bb1=3;bb3=cc0;bb5=-8;cc1=-4;ww=1;x01=1
s0_3_1 1 bb0=0;bb2=0;uu=0;vv=0;x00=0;x02=0;bb1=3/2;bb3=2*cc2**2/9;bb4=-cc2;bb5=1;cc0=2*cc2**2/9;cc1=2;ww=1;x01=1
s0_3_1 2 x02=0;x01=1;x00=0;vv=0;uu=0;cc2=0;cc0=0;bb4=0;bb3=0;bb2=0;bb0=0;bb1=(1+cc1)/(cc1*ww-cc1/2+ww);bb5=1+(1+cc1)*(cc1/2-ww)/(cc1*ww-cc1/2+ww)
s0_3_1 3 bb0=0;bb2=0;uu=0;x00=0;x02=0;bb1=8/3;bb3=128*vv**2/3;bb4=16*vv;bb5=2/3;cc0=16*vv**2;cc1=1;cc2=-8*vv;ww=5/8;x01=1
s0_3_2 0 bb2=0;bb3=0;bb5=0;cc0=0;cc1=0;cc2=0;vv=0;ww=0;x01=0;x02=0;bb0=-2;bb1=-1/uu**2;x00=1;bb4=2/uu
s0_3_2 1 bb2=0;bb3=0;bb4=0;cc0=0;cc2=0;uu=0;vv=0;x01=0;x02=0;bb0=-2;bb5=ww;cc1=-2*ww;x00=1;bb1=1/(2*ww)
s0_3_3 0 x02=0;x01=1;x00=1;vv=0;uu=0;cc2=0;cc1=-2*bb5/(bb5+1);cc0=0;bb4=0;bb3=0;bb2=0;bb0=-2*bb5-2;ww=bb5/(bb5+1);bb1=(1-bb5**2)/(2*bb5)
s0_3_6 0 bb3=0;bb4=0;cc0=0;cc2=0;vv=0;bb0=-1/3;bb1=-1/2;bb2=-2/3;bb5=-1/3;cc1=2/3;uu=-1;ww=-1;x00=1;x01=-1;x02=1
s0_3_6 1 cc1=0;vv=0;bb0=1/3;bb1=5/6;bb2=1/3;bb3=-2/3;bb4=1/3;bb5=1/3;cc0=-2/3;cc2=-1/3;uu=-1;ww=-1;x00=1;x01=-1;x02=1
s0_3_6 2 bb3=0;bb4=0;cc0=0;cc2=0;vv=0;ww=0;bb0=-7/3;bb1=1/2;bb2=-5/3;bb5=-4/3;cc1=4/3;uu=1;x00=1;x01=-1;x02=1
s0_3_6 3 cc1=0;uu=0;ww=0;bb0=4/3;bb1=-1/6;bb2=4/3;bb3=1/3;bb4=1/3;bb5=4/3;cc0=-4/3;cc2=1/3;vv=-1;x00=1;x01=-1;x02=1
s1_1 0 bb3=0;bb4=0;vv=0;ww=0;x00=0;bb1=1;bb2=-uu/4;bb5=1/2;cc0=uu/2;cc1=-cc2*uu/2 + uu**3/8
s1_1 1 bb3=0;bb4=0;vv=0;x00=0;bb1=2*bb5;bb2=-bb5*cc0;uu=(2*bb5*cc0 + 3*cc0)/(4*bb5);cc1=(-bb0*cc0 + bb5*cc0**3)/(4*bb5);cc2=(bb0 + 3*bb5*cc0**2)/(4*bb5);ww=(2*bb5 - 1)/(4*bb5)
s1_1 2 bb3=0;bb4=0;vv=0;x00=0;bb1=3;bb2=-3*uu/2;bb5=3/2;cc0=uu;ww=1/3;bb0=6*cc2 - 9*uu**2/2
s1_1 3 bb3=0;bb4=0;vv=0;x00=0;bb1=1/3;bb5=1/6;ww=-1;bb2=2*cc0/3 - uu/6;bb0=-4*cc0**2/3 - 2*cc0*uu/3 + 2*cc2/3 + uu**2/6;cc1=cc0**3 - cc0*cc2
s1_3_0 0 bb5=0;cc0=0;cc1=0;ww=0;x01=0;x02=0;bb1=-4*bb2*x00**3/27 + 2*x00/3;bb4=-bb2*x00/3;cc2=-x00/3;uu=-2*x00/3;bb0=2*bb2*x00**2/3 - 2;bb3=(4*bb2**2*x00**4 - 36*bb2*x00**2 + 81)/(162*bb2);vv=(-2*bb2*x00**2 + 9)/(18*bb2)
s3_3 0 bb0=0;bb1=0;bb4=0;bb5=0;cc0=0;cc1=0;cc2=0;bb2=-bb3/2
""".strip()

@lru_cache(None)
def model(base):
 p=base[0];j,i=map(int,base[1:].split('_'))
 return simple(j,i)if p=='s'else prepare(j,i,p=='f')
def get_graphs():
 groups={}
 for line in GRAPHS.splitlines():
  name,k,body=line.split(maxsplit=2)
  groups.setdefault(name,[]).append({S.Symbol(f.split('=')[0]):S.sympify(f.split('=')[1]) for f in body.split(';')})
 return groups
def fm(f):
 r=str(S.expand(f)).replace('**','^').replace(' ','')
 assert '/'not in r,r
 return r
def check(key,eq,te,vv,graphs):
 assert all(te)
 code=[f"ring R=0,({','.join(str(x)for x in vv)},aux),dp;","option(redSB);",
       "ideal J=std(ideal("+','.join(fm(288*f)for f in eq)+"));",
       "poly bad="+'*'.join("("+fm(288*f)+")"for f in te)+";",
       "ideal K=ideal(1);"]
 for i,g in enumerate(graphs):
    assert set(g)<=set(vv)
    assert set().union(*(u.free_symbols for u in g.values()))<=set(vv)-set(g)
    cuts=["x12^2+1"]if key=="f3_14_1"and i==0 else [];den=set()
    for v,u in g.items():
      a,b=u.as_numer_denom()
      cuts.append(fm(v*b-a))
      if b.free_symbols:den.add(fm(b))
    prod='*'.join(f'({b})'for b in sorted(den))
    body=f"eliminate(ideal({','.join(cuts)},aux*{prod}-1),aux)"if den else f"ideal({','.join(cuts)})"
    code.extend([f"ideal H{i}=std({body});",f'if(size(reduce(J,H{i}))>0||reduce(bad,H{i})==0){{"FAIL",{i};}}',f"K=intersect(K,H{i});"])
 code+=["K=std(K);int j,b;poly t;",
         "for(j=1;j<=size(K);j++){",
         "t=reduce(bad*K[j],J);",
         "for(b=0;b<=10;b++){if(t==0){break;}t=reduce(t^2,J);}",
         '"SQUARE",b;',
         '}"DONE";quit;']
 pgm='\n'.join(code)+'\n'
 p=subprocess.run(['Singular','-q'],input=pgm,capture_output=True,text=True,check=True)
 out=[t.split()for t in (p.stdout+p.stderr).splitlines()if t and not t.startswith('//')]
 assert out[-1]==['DONE']and all(t[0]=='SQUARE'for t in out[:-1]),(key,out[:5])
 powers=[int(t[1])for t in out[:-1]]
 assert all(k<=10 for k in powers),(key,powers[:20])
 return max(powers,default=0)
def allkeys():
 for p in 'shf':
  for j in range(4):
   for i in range({'s':4,'h':12,'f':24}[p]):
    base=f'{p}{j}_{i}'
    for k,patch in enumerate(patches(base)):
       key=base+f'_{k}' if patch else base
       yield key,base,patch
def test(key,base,patch,g):
 eq,te,E,D,vv=model(base)
 return check(key,eq+[S.Symbol(k)-v for k,v in patch.items()],te,vv,g)

@lru_cache(None)
def operators(j):
 p=N['characters'][j]['character']
 y=p.index(1); E=S.eye(5); t0=E[:,y]
 B=t0.row_join(S.Matrix.hstack(*(E[:,k]-p[k]*t0 for k in range(5) if k!=y)))
 a,b,c,d,e=z=S.symbols('a b c d e')
 U=[[],[[2*b,c,0,e-a,-b],[0,0,0,b,c]],
    [[2*b,c,0,e,0],[0,0,0,b,c]],
    [[2*b,c,0,e,0],[0,0,0,b,c],[0,0,0,a,b]]][j]
 T=[[0,b,2*c,-d,0]]if j==1 else [[2*a,0,-2*c,d,-e],[0,0,0,d,e]]
 cols=[S.eye(40)]
 for v in U+T:
    A=B.inv()*S.Matrix(v).jacobian(z).T*B
    assert not any(A[0,1:])
    Z=(wedge(S.eye(5)+A)-wedge(S.eye(5)-A))/2
    cols += [S.kronecker_product(S.eye(10),A[1:,1:])-S.kronecker_product(Z.T,S.eye(4))]
 return [C.todok()for C in cols],len(T)
def rankfunction(vv,g,L,gaussian):
 sy=sorted(set(vv)-set(g),key=str)
 if gaussian:sy.remove(S.Symbol('x12'))
 base=S.QQ_I if gaussian else S.QQ
 K=base.frac_field(*sy)if sy else base
 vals=dict(zip(sy,K.gens))if sy else {}
 if gaussian:vals[S.Symbol('x12')]=K.convert(S.I)
 def to(f):
    if f in vals:return vals[f]
    if f.is_Rational:return K.convert(f)
    if f.is_Add:return sum(map(to,f.args),K.zero)
    if f.is_Mul:return S.prod(map(to,f.args),start=K.one)
    if f.is_Pow:return to(f.base)**int(f.exp)
    raise ValueError(str(f))
 vals.update({k:to(v)for k,v in g.items()})
 return [to(f) for f in L],K
def projrank(j,vv,g,E,D,gaussian):
 v,K=rankfunction(vv,g,list(D.row_join(E).T),gaussian)
 cols,t=operators(j)
 piv={}
 ranks=[]
 for C in cols:
    row=[K.zero]*40
    for (i,h),c in C.items():
        if v[h]:row[i]+=v[h]*int(c)
    for i,r in piv.items():
        if row[i]:
            u=row[i]/r[i]
            row=[a-b*u if b else a for a,b in zip(row,r)]
    k=next((i for i,x in enumerate(row)if x),None)
    if k!=None:piv[k]=row
    ranks.append(len(piv))
 return [ranks[-1-t],ranks[-1],1+t+ranks[-1-t]-ranks[-1]]
def dimfix(base,patch):
 if base=='h3_11':return 2
 if base in ('f1_23','s1_3'):return 1+sum(patch.values())
 if base in ('f3_14','f3_15','h3_7'):return 2*sum(patch.values())
 return sum(patch.values())

def verify():
    data={}
    gg=get_graphs()
    assert set(gg)<={k for k,_,_ in allkeys()}
    for key,base,patch in allkeys():
        eq,te,E,D,vv=model(base)
        if base=='f2_21':
            rr,x02,x03=S.symbols("rr x02 x03")
            assert rr*x02 in eq
            assert 2*rr*x03 in [q.subs(x02,0)for q in eq]
        graphs=gg.get(key,[])
        b=test(key,base,patch,graphs)
        rows=[]
        for i,g in enumerate(graphs):
            gaussian=key=="f3_14_1" and i==0
            free=sorted(str(v)for v in set(vv)-set(g))
            u,v,tau=projrank(int(key[1]),vv,g,E,D,gaussian)
            d=len(free)-int(gaussian)+dimfix(base,patch)
            rows.append(dict(free=free,conjugate_pair=gaussian,
                            dimension_bound=d,unipotent_plus_scalar=u,
                            projective_plus_scalar=v,tau=tau))
        data[key]=dict(fixed=patch,max_squarings=b,graphs=rows)
    summary={}
    for p in 'shf':
        for j in range(4):
            code=p+str(j)
            a=[g for k,d in data.items()if k.startswith(code)
               for g in d["graphs"] for _ in range(1+int(g["conjugate_pair"]))]
            b=[g for g in a if g["tau"]==1]
            summary[code]=[len(a),len(b),max([g["dimension_bound"]for g in b],default=0)]
    return dict(charts=data,summary=summary)

def main():
    parser=ArgumentParser()
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--certificate",type=Path,default=DEST)
    a=parser.parse_args()
    assert __debug__
    data=verify()
    body=json.dumps(data,sort_keys=True,indent=2)+"\n"
    if a.write:a.certificate.write_text(body)
    assert a.certificate.read_text()==body
    print("Verified Lie charts of plane 90.",data["summary"])

if __name__=="__main__":
    main()
