#!/usr/bin/env python3
"""Exact Artin thickness fifteen on the fivefold additive-stabilizer component.

Construct a parameter-preserving Poisson family over a fixed length-fifteen
Artin algebra, checking EVERY Jacobi coefficient in that algebra.  All 105
image directions, 15 orbit directions, two actual parameters and four normal
directions are retained.  The previous full tangent-cone upper bound and a
formal inverse-function/Hilbert-function argument identify the full completed
local ring; this is not an inference from stabilization of finite jets.
Requires SymPy and python-flint. No Singular and no scratch files are used.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq as F
import verify_fivefold_affine_nonintegrable as A
L,P,V=A.L,A.P,A.V
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_affine_thickness.json'

def canonical_data():
    p,q=S.symbols('p q');x,y,r,s=S.symbols('x y r s')
    relations=[x*x+2*x*y+y*y/2+r*s,r*r,s*s,
      x*y*y+S.Rational(3,10)*y**3,x*y*r+y*y*r/4,
      x*y*s+y*y*s/4,x*r*s,y*r*s]
    Z=s/(32*(q-p));W=r+Z/2
    v1=y+12*W+(8-4*q)*Z
    U=x+(-2*p-10)*W+(p+q)*Z
    v3=(p+2)*Z
    aa=(-8*p-11)/2
    bb=(12*p*p+47*p-2*q+50)/(4*(p+2)**2)
    v0=U-S.Rational(2,3)*aa*v1*W-S.Rational(2,3)*bb*v1*v3
    return {'canonical_generators':list(map(str,relations)),
      'relative_to_canonical_inverse':list(map(str,[v0,v1,W,v3]))}

def compute():
    st=time.monotonic(); E0,w,Q0,lie0=A.C.chart_model(); dat=A.compute()
    point0=V.combine({i:F(a) for i,a in dat['sample_Euler_coordinates']},E0)
    Ds=L.Span(); row_order=[]
    for i,e in enumerate(E0):
     before=set(Ds.pivots)
     Ds.add(P.sparse_column(P.linearized(point0,e)),i)
     if len(Ds.pivots)>len(before):row_order.append(next(iter(set(Ds.pivots)-before)))
    print('sample',len(Ds),time.monotonic()-st,flush=True)
    K,p,q=S.field('p,q',S.QQ)
    def cv(a):return K.from_expr(S.Rational(str(a)))
    def cb(b):return [{m:cv(a) for m,a in e.items()} for e in b]
    E=list(map(cb,E0));Q=list(map(cb,Q0));lie=list(map(cb,lie0))
    class Span:
     def __init__(self):self.pivots=[];self.selected=[]
     def solve(self,col):
      v=col.copy();lift={}
      for row,old,oldlift in self.pivots:
       a=v.get(row,K.zero)
       if a:L.accumulate(v,old,-a);L.accumulate(lift,oldlift,a)
      return v,lift
     def add(self,col,index,pivot=None):
      v,lift=self.solve(col);lift={i:-a for i,a in lift.items()};lift[index]=K.one
      if not v:return False,lift
      row=min(v, key=lambda k:(max(map(sum,v[k].numer))+max(map(sum,v[k].denom)), len(v[k].numer)+len(v[k].denom),k)) if pivot is None else pivot;a=v[row]
      self.pivots.append((row,{r:c/a for r,c in v.items()},{i:c/a for i,c in lift.items()}));self.selected.append(index)
      return True,lift
     def __len__(self):return len(self.pivots)
    family=A.make_family(Q)
    values=[p,q,K(4),K(4),K(1)]
    point=[{} for _ in P.pairs]
    for m,b in family.items():
     a=K.one
     for i in m:a*=values[i]
     point=P.badd(point,b,a)
    cols=[P.sparse_column(P.linearized(point,e)) for e in E]
    D=Span()
    for i,r in zip(Ds.selected,row_order):D.add(cols[i],i)
    print('genericimage',len(D),time.monotonic()-st,flush=True)
    normals=[];normalrows=[]
    for i in [88,97,104,118]:
     rem,lift=D.solve(cols[i]);assert not rem
     row={j:-a for j,a in lift.items()};row[i]=K.one
     normalrows.append(row);normals.append(V.combine(row,E))
    print('normalvectors', [sum(len(e) for e in b) for b in normals], time.monotonic()-st,flush=True)

    cache={}
    def clear(b):
     key=id(b)
     if key not in cache:
      den=K.ring.one
      for e in b:
       for a in e.values():den=den.lcm(a.denom)
      num=[{m:a.numer*(den//a.denom) for m,a in e.items()}for e in b]
      cache[key]=(num,den,b)
     return cache[key][:2]
    def fastbracket(left,right):
     nl,dl=clear(left);nr,dr=clear(right);den=dl*dr
     return {key:K.new(a,den)for key,a in P.sparse_column(P.linearized(nl,nr)).items()}

    can=canonical_data()
    x=S.symbols('x y r s');sp,sq=S.symbols('p q'); cg=[S.sympify(a)for a in can['canonical_generators']];GB=S.groebner(cg,*x,order='grevlex')
    NF={}
    def nf(m):
     if len(m)>=4:return {}
     if m not in NF:
      rem=GB.reduce(S.prod((x[i]for i in m),start=S.Integer(1)))[1]
      NF[m]={tuple(i for i,e in enumerate(ex)for _ in range(e)):cv(a)for ex,a in S.Poly(rem,*x).terms()if a}
     return NF[m]
    zexpr=[S.sympify(a)for a in can['relative_to_canonical_inverse']]
    terms={}
    for n,ex in zip(normals,zexpr):
     for mon,a in S.Poly(S.expand(ex),*x).terms():
      m=tuple(i for i,e in enumerate(mon)for _ in range(e));factor=K.from_expr(a)
      for mm,v in nf(m).items():terms[mm]=P.badd(terms.get(mm,[{}for _ in P.pairs]),n,factor*v)
    for deg in (2,3):
     rhs={};old=sorted(terms.items(),key=lambda z:(len(z[0]),z[0]))
     for ii,(m,left)in enumerate(old):
      for n,right in old[ii:]:
       if len(m)+len(n)!=deg:continue
       nfm=nf(tuple(sorted(m+n)))
       if not nfm:continue
       col=fastbracket(left,right)
       for mm,v in nfm.items():L.accumulate(rhs.setdefault(mm,{}),col,v*(K(1)/2 if m==n else K.one))
     for m,col in rhs.items():
      rem,lift=D.solve(col)
      assert not rem,(deg,m,len(rem))
      terms[m]=P.badd(terms.get(m,[{}for _ in P.pairs]),V.combine({i:-a for i,a in lift.items()},E))
     print('ARTINDEG',deg,'rhs',len(rhs),'terms',len(terms),'seconds',time.monotonic()-st,flush=True)

    # Degree >=4 is zero in the Artin algebra. These are every Jacobi coefficient.
    full={};old=[((),point)]+sorted(terms.items(),key=lambda z:(len(z[0]),z[0]))
    for ii,(m,left)in enumerate(old):
     for n,right in old[ii:]:
      nfm=nf(tuple(sorted(m+n)))
      if not nfm:continue
      col=fastbracket(left,right)
      for mm,v in nfm.items():L.accumulate(full.setdefault(mm,{}),col,v*(K(1)/2 if m==n else K.one))
    assert not any(full.values()),[(m,len(a))for m,a in full.items()if a]
    print('ALL_JACOBI_ARTIN_PASS',time.monotonic()-st,flush=True)

    # Every coefficient used in the lift is regular at the actual sample.
    def ev(a):
        a=K(a)
        num=S.sympify(str(a.numer)).subs({sp:2,sq:4})
        den=S.sympify(str(a.denom)).subs({sp:2,sq:4})
        assert den != 0
        return F(str(num/den))
    for b in terms.values():
        for c in b:
            for a in c.values():ev(a)
    normal0=[[{m:ev(a)for m,a in c.items()}for c in b]for b in normals]
    orb=[P.lie_derivative(v,point0)for v in lie0]+[point0]
    orbspan=L.Span()
    for i,b in enumerate(orb):orbspan.add(P.sparse_column(b),i)
    assert len(orbspan)==15
    f0=A.make_family(Q0)
    dp=P.badd(f0[(0,)],f0[(0,3)],4)
    dq=P.badd(f0[(1,)],f0[(1,3)],4)
    allcols=[orb[i]for i in orbspan.selected]+[dp,dq]+normal0+[E0[i]for i in Ds.selected]
    assert len(allcols)==126
    assert L.rank([P.sparse_column(b)for b in allcols])==126
    change=S.Matrix(zexpr).jacobian(x)
    det=S.factor(change.subs({v:0 for v in x}).det())
    assert S.factor(det-(sp+2)/(32*(sq-sp)))==0
    basis=[m for degree in range(4)for m in itertools.combinations_with_replacement(range(4),degree)
           if nf(m)=={m:K.one}]
    assert len(basis)==15
    hilbert=[sum(len(m)==d for m in basis)for d in range(4)]
    assert hilbert==[1,4,7,3]
    # Verify degree-four nilpotence in the actual homogeneous ideal, before using it.
    for m in itertools.combinations_with_replacement(range(4),4):
        assert GB.reduce(S.prod(x[i]for i in m))[1]==0
    mul=[]
    for i in range(4):
        mul.extend([[S.Rational(str(nf(tuple(sorted(m+(i,)))).get(n,K.zero)))for m in basis]for n in basis])
    assert S.Matrix(mul).rank()==11
    socle=[(2,3),(1,1,1),(1,1,2),(1,1,3)]
    assert all(not nf(tuple(sorted(m+(i,))))for m in socle for i in range(4))
    # Recover Euler coefficients in every Artin basis direction. This independently
    # checks that the entire nilpotent lift remains globally regular on Y_5.
    co=L.Span()
    for i,e in enumerate(E0):co.add(P.sparse_column(e),i)
    def eco(b):
        out={};col=P.sparse_column(b)
        for pivot,(old,lift) in sorted(co.pivots.items()):
            a=col.get(pivot,K.zero)
            if a:
                L.accumulate(col,{k:cv(v)for k,v in old.items()},-a)
                L.accumulate(out,{k:cv(v)for k,v in lift.items()},a)
        assert not col
        return [[i,str(a)]for i,a in sorted(out.items())]
    euler_terms=[[list(m),eco(b)]for m,b in sorted(terms.items(),key=lambda z:(len(z[0]),z[0]))]
    # Their denominators suffice for the displayed family and all identities.
    denominators=set()
    for m,row in euler_terms:
        for i,a in row:
            den=S.denom(S.cancel(S.sympify(a)))
            for f,e in S.factor_list(den)[1]:
                assert f.subs({sp:2,sq:4})!=0
                if not f.is_Number:denominators.add(str(f))
    return {'version':'v0.27','date':'2026-12-07','field':'Q(p,q)',
     'dense_family_fixed_s_t_gamma':[4,4,1],'sample_parameters':[2,4,4,4,1],
     'full_Euler_dimension':126,'full_image_rank':105,'H_orbit_dimension':15,
     'actual_parameter_count':2,'nilpotent_normal_count':4,
     'sample_all_direction_formal_coordinate_rank':126,
     'canonical_variable_order':list(map(str,x)),
     'canonical_generators':can['canonical_generators'],
     'canonical_Groebner_basis':[str(g.as_expr())for g in GB.polys],
     'Artin_standard_monomials':list(map(list,basis)), 'Hilbert_function':hilbert,
     'Artin_length':15,'maximal_ideal_nilpotence_index':4,
     'socle_dimension':4,'socle_basis':list(map(list,socle)),
     'normal_Euler_coefficients':[[[i,str(a)]for i,a in sorted(row.items())]for row in normalrows],
     'relative_to_canonical_inverse':can['relative_to_canonical_inverse'],
     'linear_coordinate_change_determinant':str(det),
     'Artin_lift_Euler_coefficients':euler_terms,
     'all_Jacobi_coefficients_zero_in_Artin_algebra':True,
     'lift_denominator_factors':sorted(denominators),
     'all_lift_coefficients_regular_at_sample':True,
     'previous_full_tangent_cone_bound_recomputed':True,
     'previous_initial_Artin_length':dat['initial_Artinian_length'],
     'sample_full_completion':'C[[u1,...,u17]] tensor A',
     'sample_unique_component':'C^Ga_17','generic_multiplicity':15,
     'generic_Artin_algebra':'A','Cohen_Macaulay_type':4,
     'formal_identification_uses_manuscript_Hilbert_comparison':True}


def main():
    parser=ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS fivefold affine thickness: full completion, Artin length 15, Hilbert (1,4,7,3), type 4')
if __name__=='__main__':main()
