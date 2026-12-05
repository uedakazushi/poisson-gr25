#!/usr/bin/env python3
"""Reconstructed v0.6 exact checks (not yet executed after recovery).

Uses the existing chart arithmetic. Run from repository root:
  python scripts/verify_recovered_v06.py
  python scripts/verify_recovered_v06.py --singular-input /tmp/gr25-v06.sing
  Singular /tmp/gr25-v06.sing
The Singular input checks the two quadratic-ideal claims in characteristic 0.
The normalizer argument and the remaining pure rank-two slice computation
are in notes/recovered-v06.md, not certified by this script.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json
import polyvectors as P
from verify_pure_twenty import open_orbit_point
from verify_bd_components import rational_kernel
from verify_borel_reduction import reflection
from verify_nilpotent_component import (
    from_B, obstruction_projection, quadratic_obstructions)
from verify_rank_four_twenty_five import joint_family, jacobi_joint, pfaffian_joint

def zero():
    return [{} for _ in P.pairs]

def e(i,j):
    return P.vf(i-1,j-1)

def vadd(v,w,c=1):
    return [P.add(p,q,c) for p,q in zip(v,w)]

def h(i):
    return vadd(e(i,i),e(5,5),-1)

def wed(i,j,k,l):
    return P.wedge(e(i,j),e(k,l))

def rank(vectors):
    return rational_kernel([P.sparse_column(v) for v in vectors])[0]

def eval_params(f,values):
    out=[]
    for p in f:
        q={}
        for m,c in p.items():
            factor=c
            for x,d in zip(values,m[:5]):factor*=x**d
            q[m[5:]]=q.get(m[5:],0)+factor
        out.append({m:c for m,c in q.items() if c})
    return out

def nonlinear():
    q=open_orbit_point()
    n5=P.wedge(e(1,2),vadd(vadd(h(3),h(1),-4),h(2),2))
    n11=P.wedge(e(5,3),vadd(h(1),h(2)))
    for ijkl in [(1,3,5,1),(2,3,5,2),(4,3,5,4)]:
        n11=P.badd(n11,wed(*ijkl),2)
    n12=wed(1,2,4,2)
    n13=P.badd(wed(1,2,5,2),wed(1,2,4,3),-1)
    n14=wed(1,2,5,3)
    n16=P.badd(wed(4,2,5,3),wed(1,3,5,3),-1)
    n17=wed(4,3,5,3)
    A,B=wed(1,2,4,3),wed(1,3,5,3)
    # Multiply the rational family by 2(1+5a). Parameters a,b,c,d,t.
    terms={}
    def record(mon,v,c,den=True):
        mon=tuple(sorted(mon))
        terms[mon]=P.badd(terms.get(mon,zero()),v,c)
        if den:
            mon=tuple(sorted(mon+(0,)))
            terms[mon]=P.badd(terms.get(mon,zero()),v,5*c)
    for mon,v,c in [((),q,2),((0,),n5,2),((0,4),n11,2),
          ((1,),n12,4),((2,),n13,2),((3,),n14,2),
          ((1,4),n16,-2),((2,4),n17,4),
          ((0,2,4,4),n17,10),((0,2,4),A,-5)]:
        record(mon,v,c)
    record((0,1,4),B,-10,False)
    joint=joint_family(zero(),terms)
    assert not any(jacobi_joint(joint))
    assert not pfaffian_joint([[P.entry(joint,i,j) for j in range(6)] for i in range(6)])
    for v in [e(1,2),e(5,3)]:
        # Lie derivative in the six chart variables, coefficientwise.
        assert all(not any(P.lie_derivative(v,p)) for p in terms.values())
    vals=[1,2,3,4,2]
    sample=eval_params(joint,vals)
    sample=P.badd(zero(),sample,Q(1,12))
    orbit=[P.lie_derivative(f,sample) for f in P.vectors]
    assert rank(orbit)==22
    assert rank([P.linearized(sample,b) for b in P.B])==225
    # Differentiate the polynomial family; scalar normalization is itself
    # accounted for by the correction from differentiating the denominator.
    dirs=[P.badd(zero(),eval_params([P.diff(p,i) for p in joint],vals),Q(1,12))
          for i in range(5)]
    dirs[0]=P.badd(dirs[0],sample,-Q(5,6))
    assert rank(orbit+dirs)==25
    ids=[0,1,2,4];point=[1,0,0,1,2,3]
    assert P.pfaffian([[P.evaluate(P.entry(sample,i,j),point) for j in ids] for i in ids])==456
    # Leading weight-one orbit calculation: the quotient by weight two.
    # Under diag(z,1,1,z,z) the chart coordinates have weights
    # (-1,0,0,1,0,1), since the first two basis vectors have weights 1,0.
    wt=(-1,0,0,1,0,1)
    def weight_one(v):
        return [{m:c for m,c in p.items()
                 if wt[i]+wt[j]-sum(a*b for a,b in zip(wt,m))==1}
                 for p,(i,j) in zip(v,P.pairs)]
    assert rank([weight_one(P.lie_derivative(f,q)) for f in
                 [h(1),h(2),h(3),h(4),e(1,4),e(5,4)]]
                +[weight_one(n5),weight_one(n11)])==8
    # The normal direction of the arc at q, compared with stored normals.
    witness=json.loads((Path(__file__).resolve().parents[1]/
        'certificates/nilpotent_component.json').read_text())['dimension_bound_witness']
    norms=[from_B(r) for r in witness['normal_B_coefficients']]
    arc=zero()
    for v,c in [(n5,1),(n11,1),(n12,2),(n13,1),(n14,1),(n16,-1),(n17,2)]:
        arc=P.badd(arc,v,c)
    target=zero()
    for i,c in [(5,1),(11,1),(12,2),(13,1),(14,1),(16,-1),(17,2)]:
        target=P.badd(target,norms[i],c)
    oq=[P.lie_derivative(f,q) for f in P.vectors]
    assert rank(oq+[P.badd(arc,target,-1)])==20
    print("PASS: nonlinear family, generic rank, sample dimensions and leading quotient")
    return [{tuple(m):c for m,c in row} for row in witness['quadratic_obstruction_generators']]

INDICES=[0,1,2,3,4,5,6,7,9,10,11,13,14,15,17,18,19,20,21,23,24,25,27,28,29,31,32,33,36,37,40,41,42,45,46,49,50,53,54,57,58,62,66,70,74,86,87,88,90,91,92,94,95,96,98,99,100,101,102,103,105,106,108,109,110,112,114,116,118,119,120,123,125,127,129,131,133,136,141,145,156,157,158,160,161,162,164,165,166,167,169,171,172,175,176,179,180,181,183,185,188,189,192,194,200,210,211,212,214,215,216,217,221,222,225,226,227,231,235,236,248,249,250,255,256,261]
NORMALS=[{19:1},{20:1},{21:2,0:-1},{22:1},{23:1},{25:1},{26:1},{32:1,31:-1,4:1},{34:2,1:-1},{39:1,6:1},{41:1,5:1},{42:2,2:-1},{45:1,4:2},{63:1},{64:1},{70:2,69:-2,0:1},{99:1},{101:1,78:-1,43:-1},{103:1,72:-1,36:-2}]

def pure_minus():
    basis=[P.badd(P.B[i],reflection(P.B[i]),-1) for i in INDICES]
    assert rank(basis)==126
    q=P.badd(wed(1,4,1,5),wed(2,4,2,5))
    normal=[]
    for row in NORMALS:
        v=zero()
        for i,c in row.items():v=P.badd(v,basis[i],c)
        normal.append(v)
    orbit=[P.lie_derivative(f,q) for f in P.vectors]
    assert rank(orbit)==11 and rank(orbit+normal)==30
    assert not any(P.linearized(q,q))
    assert all(not any(P.linearized(q,n)) for n in normal)
    r,project=obstruction_projection([P.sparse_column(P.linearized(q,v)) for v in basis])
    assert r==96
    obs=quadratic_obstructions(normal,project)
    assert len(obs)==25 and sum(map(len,obs))==89
    assert rank(orbit+[P.badd(wed(1,1,1,3),normal[7],-Q(1,2))])==11
    print("PASS: pure-minus normal slice and 25 quadratic obstructions")
    return obs

def pure_plus():
    basis=[P.badd(b,reflection(b)) for b in P.B]
    q4=P.badd(wed(1,4,2,4),wed(1,5,2,5))
    q9=wed(1,5,2,5)
    q10=P.badd(q9,wed(3,5,4,5))
    q11=wed(1,1,2,1)
    for q,d in [(q4,26),(q9,47),(q10,26),(q11,47)]:
        assert not any(P.linearized(q,q))
        assert rank([P.linearized(q,b) for b in basis])==126-d
    for q,v,point,ids,pf in [
      (q11,wed(2,3,4,3),[1,2,3,4,5,6],[0,1,2,3],-16),
      (q10,P.badd(wed(1,2,3,5),wed(1,5,3,2)),[1,0,0,1,2,3],[0,1,2,4],-32)]:
        assert P.badd(v,reflection(v),-1)==zero()
        assert not any(P.linearized(q,v)) and not any(P.linearized(v,v))
        sample=P.badd(q,v)
        assert not P.bivector_pfaffian(sample)
        assert P.pfaffian([[P.evaluate(P.entry(sample,i,j),point) for j in ids] for i in ids])==pf
    print("PASS: pure-plus rank-four model and rank-two pencils")

def singular_poly(p):
    return '+'.join(str(c)+''.join('*x'+str(i) for i in m) for m,c in p.items()) or '0'

def singular_input(path,nonlinear_obs,pure_obs):
    def ring(n):
        return "ring r"+str(n)+"=0,("+','.join('x'+str(i) for i in range(n))+"),dp;\n"
    def ideal(name,obs):
        return "ideal "+name+"="+',\n'.join(map(singular_poly,obs))+";\n"
    s='LIB "elim.lib";\n'+ring(18)+ideal('I',nonlinear_obs)
    s+='ideal H=x5*x11;\nideal S=sat(I,H)[1];\nif(dim(std(S))>5){ERROR("nonlinear dimension bound failed");}\n'
    s+=ring(19)+ideal('I',pure_obs)
    s+='ideal A=x2,x7,x12,x15;\nideal H=x0*x3;\n'
    s+='''ideal J=x0*x4-x1*x3,
2*x0*x12-x3*(3*x15-x2),
x3*(x7-x12)-2*x0*(x15-x2),
x3*x6-x0*(2*x11+x14),
x0*(x9-x6)-x3*(x14-x11),
2*x0*x3*x10-x0^2*(2*x8+x13)+x3^2*(x8-x13),
x0*(x5-x10)-x3*(x8-x13),
x16,x17,x18;
ideal N=sat(J,H)[1];
ideal K=intersect(A,N);
if(size(reduce(I,std(K)))!=0 || size(reduce(K,std(I)))!=0){ERROR("pure intersection identity failed");}
if(dim(std(N))!=9){ERROR("pure dimension failed");}
"PASS: both characteristic-zero ideal checks";
quit;
'''
    path.write_text(s)

if __name__=='__main__':
    p=ArgumentParser();p.add_argument('--singular-input',type=Path)
    args=p.parse_args()
    n=nonlinear(); m=pure_minus();pure_plus()
    if args.singular_input:singular_input(args.singular_input,n,m)
