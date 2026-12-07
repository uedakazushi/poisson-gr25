#!/usr/bin/env python3
"""The general full local ring of C3_9, including all 56 Euler directions.

v0.23, 2026-12-07.  Exact arithmetic over Q(r), using univariate FLINT
polynomials.  No sampled value of r is substituted.  The actual H action
and the parameter r provide nine smooth coordinates; the other 47 ambient
coordinates split into 44 Jacobi-image coordinates and three kernel normals.
Fourth-order ideal membership proves n^4=0 by the relative Nakayama lemma.
The compact finite algebra below is therefore the entire relative formal
ring, not merely its third/fourth jet or a specified pointwise slice.

Default: recompute the certificate and compare it with the tracked JSON.
--write: recompute and replace only this script's certificate.
--singular PATH: additionally check the finite fourth-jet ideal using Singular.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import time

import verify_fourfold_R1_membership as R
F,L,P = R.F,R.L,R.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fourfold_cubic_nine_local.json'

from flint import fmpq, fmpq_poly
import sympy as S
UNIT_POLYNOMIALS = {}

def remember_unit(p):
    if p.degree() <= 0:
        return
    p = p / p.leading_coefficient()
    UNIT_POLYNOMIALS[tuple(str(c) for c in p.coeffs())] = p

class RF:
    __slots__=('n','d')
    def __init__(self,n=0,d=1):
        if isinstance(n,RF):
            assert d==1
            self.n,self.d=n.n,n.d;return
        if not isinstance(n,fmpq_poly):n=fmpq_poly(n if isinstance(n,(list,tuple)) else [fmpq(str(n))])
        if not isinstance(d,fmpq_poly):d=fmpq_poly(d if isinstance(d,(list,tuple)) else [fmpq(str(d))])
        if not d:raise ZeroDivisionError
        if not n:self.n,self.d=fmpq_poly(),fmpq_poly([1]);return
        g=n.gcd(d)
        if g.degree()>0:n,d=n//g,d//g
        c=d.leading_coefficient();self.n,self.d=n/c,d/c
    def __bool__(self):return bool(self.n)
    def __neg__(self):return RF(-self.n,self.d)
    def __add__(self,o):
        o=o if isinstance(o,RF) else RF(o)
        if not self:return o
        if not o:return self
        if self.d==o.d:return RF(self.n+o.n,self.d)
        g=self.d.gcd(o.d)
        a,b=self.d//g,o.d//g
        return RF(self.n*b+o.n*a,a*o.d)
    __radd__=__add__
    def __sub__(self,o):return self+-RF(o)
    def __rsub__(self,o):return RF(o)+-self
    def __mul__(self,o):
        o=o if isinstance(o,RF) else RF(o)
        if not self or not o:return RF()
        a,b=self.n,self.d;c,d=o.n,o.d
        g=a.gcd(d);h=c.gcd(b)
        if g.degree()>0:a,d=a//g,d//g
        if h.degree()>0:c,b=c//h,b//h
        return RF(a*c,b*d)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=o if isinstance(o,RF) else RF(o)
        remember_unit(o.n)
        return self*RF(o.d,o.n)
    def __rtruediv__(self,o):return RF(o)/self
    def __pow__(self,n):
        assert isinstance(n,int)
        if n>=0:return RF(self.n**n,self.d**n)
        return RF(self.d**(-n),self.n**(-n))
    def __eq__(self,o):
        o=o if isinstance(o,RF) else RF(o)
        return self.n==o.n and self.d==o.d
    def __str__(self):
        n=str(self.n).replace('x','r').replace('^','**')
        if self.d==1:return n
        d=str(self.d).replace('x','r').replace('^','**')
        return '('+n+')/('+d+')'
    def as_expr(self):return S.sympify(str(self))
class FF:
    zero=RF(0);one=RF(1)
    @staticmethod
    def from_expr(e):
        n,d=S.fraction(S.cancel(e));r=S.Symbol('r')
        coeff=lambda p:[fmpq(str(a)) for a in reversed(S.Poly(p,r,domain=S.QQ).all_coeffs())]
        return RF(coeff(n),coeff(d))

K=FF();r=RF([0,1])

def k(a):
    return a if isinstance(a,RF) else RF(str(a))


def add(target,row,scalar):
    for m,c in row.items():
        z=target.get(m,K.zero)+scalar*c
        if z:target[m]=z
        elif m in target:del target[m]


class Span:
    def __init__(self):
        self.pivots={};self.selected=[];self.relations=[]
    def add(self,row,index):
        v={m:k(a) for m,a in row.items() if a};lift={index:K.one}
        while v:
            m=min(v);a=v[m]
            if m not in self.pivots:
                self.pivots[m]=({n:c/a for n,c in v.items()},
                                {j:c/a for j,c in lift.items()})
                self.selected.append(index);return True,lift
            old,ol=self.pivots[m];add(v,old,-a);add(lift,ol,-a)
        self.relations.append(lift);return False,lift
    def solve(self,row):
        v={m:k(a) for m,a in row.items() if a};lift={}
        for m,(old,ol) in sorted(self.pivots.items()):
            a=v.get(m,K.zero)
            if a:add(v,old,-a);add(lift,ol,a)
        return v,lift
    def __len__(self):return len(self.pivots)


def rank(rows):
    space=Span()
    for i,row in enumerate(rows):space.add(row,i)
    return len(space)


def multiply(a,b,degree):
    out={}
    for m,c in a.items():
        for n,d in b.items():
            if len(m+n)<=degree:add(out,{tuple(sorted(m+n)):c*d},K.one)
    return out


def evaluate(row,substitutions,degree,cache):
    out={}
    for m,a in row.items():
        if not m:term={():K.one}
        elif len(m)==1:term=substitutions[m[0]]
        else:
            if m not in cache:
                term={():K.one}
                for i in m:term=multiply(term,substitutions[i],degree)
                cache[m]=term
            term=cache[m]
        add(out,term,a)
    return out


def monomials(degree):
    return [m for d in range(degree+1)
            for m in combinations_with_replacement(range(3),d)]


def jet_span(equations,degree):
    mons=monomials(degree);lookup={m:i for i,m in enumerate(mons)}
    space=Span();generators=[]
    for i,row in enumerate(equations):
        if not row:continue
        low=min(map(len,row))
        for m in mons:
            if len(m)>degree-low:break
            value=multiply(row,{m:K.one},degree)
            if value:generators.append((i,m,value))
    # Sparse/low-height rows first avoid gratuitously large rational witnesses.
    def complexity(item):
        value=item[2]
        return (len(value),sum(len(str(a.n))+len(str(a.d)) for a in value.values()),
                item[0],item[1])
    generators.sort(key=complexity)
    for i,(_,_,value) in enumerate(generators):
        space.add({lookup[n]:a for n,a in value.items()},i)
    return space,generators,mons,lookup


def encode(row):return [[i,str(a)] for i,a in sorted(row.items()) if a]
def encode_poly(row):return [[list(m),str(a)] for m,a in sorted(row.items()) if a]
def digest(value):return sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()


def compact_model():
    D=1692*r*r-143*r-1;E=360*r*r-223*r-2;b0=2*r-3
    a=2*(7704*r**3-1441*r*r+28*r-3)/E
    b=-(4320*r**3-962*r*r-253*r-13)/E
    c=(1832*r*r-528*r-9)/E
    forms=[{(0,0,0):D,(0,0,1):-3*(9*r-1)*(40*r+7),
            (0,1,1):278*r-33,(1,1,1):-(90*r-13)},
           {(0,2):K.one,(1,1,1):K.one},
           {(1,2):K.one,(0,0,1):a,(0,1,1):b,(1,1,1):c},
           {(2,2):K.one}]
    # x=alpha-(2r-1)/(4r)*beta, y=(2r-3)*beta;
    # z is an invertible linear normal coordinate plus a quadratic correction.
    x={(0,):K.one,(1,):-(2*r-1)/(4*r)};y={(1,):b0}
    GA=-b0*(25920*r**4-41076*r**3+22208*r*r+355*r+9)
    GB=6576*r**4-44224*r**3+35812*r*r-9860*r-103
    GC=-3*b0*b0*E
    z={(2,):4*r*b0*b0*D/GC}
    add(z,multiply(x,y,3),GA/GC);add(z,multiply(y,y,3),GB/GC)
    substitutions={0:x,1:y,2:z}
    transformed=[evaluate(row,substitutions,3,{}) for row in forms]
    determinant=-4*r*b0*D/(3*E)
    assert determinant
    # The normal linear coordinate determinant follows directly from the map.
    assert y[(1,)]*z[(2,)]==determinant
    basis=[(),(0,),(1,),(2,),(0,0),(0,1),(1,1),
           (0,0,1),(0,1,1),(1,1,1)]
    # A socle vector outside m^3 must be a combination of z,x^2,xy,y^2.
    # Eliminating three coefficients leaves these three scalar conditions.
    socle_polys=[D*E-2*(7704*r**3-1441*r*r+28*r-3)*(90*r-13),
      -3*(9*r-1)*(40*r+7)*E+(4320*r**3-962*r*r-253*r-13)*(90*r-13),
      (278*r-33)*E-(1832*r*r-528*r-9)*(90*r-13)]
    gcd=socle_polys[0].n
    for p in socle_polys[1:]:gcd=gcd.gcd(p.n)
    assert gcd.degree()==0
    return forms,transformed,substitutions,basis,socle_polys


def unit_factors():
    factors={}
    for poly in UNIT_POLYNOMIALS.values():
        _,parts=poly.factor()
        for q,_ in parts:
            q=q/q.leading_coefficient()
            factors[tuple(str(c) for c in q.coeffs())]=q
    return sorted(factors.values(),key=lambda p:(p.degree(),str(p)))


def singular_check(executable,residual_four,compact_forms):
    names=['x','y','z']
    def polynomial(row):
        return '+'.join('('+str(c).replace('**','^')+')'+
                        ''.join('*'+names[i] for i in m)
                        for m,c in sorted(row.items())) or '0'
    fifth=[{m:K.one} for m in combinations_with_replacement(range(3),5)]
    fourth=[{m:K.one} for m in combinations_with_replacement(range(3),4)]
    script='ring R=(0,r),(x,y,z),ds;\n'
    script+='ideal I='+','.join(polynomial(p) for p in residual_four+fifth)+';\n'
    script+='ideal G=std(I);\nideal M='+','.join(polynomial(p) for p in fourth)+';\n'
    script+='if(vdim(G)!=10 || reduce(M,G)!=0){ERROR("fourth jet failed");}\n'
    script+='ideal C='+','.join(polynomial(p) for p in compact_forms+fourth)+';\n'
    script+='ideal B=std(C);\nif(vdim(B)!=10){ERROR("compact length failed");}\n'
    script+='print("CUBIC_NINE_SINGULAR_PASS");\nquit;\n'
    with TemporaryDirectory(prefix='cubic-nine-') as temp:
        path=Path(temp)/'check.sing';path.write_text(script)
        result=subprocess.run([executable,'-q',str(path)],capture_output=True,text=True,check=True)
    assert 'CUBIC_NINE_SINGULAR_PASS' in result.stdout and 'error' not in result.stdout.lower(),result.stdout+result.stderr


def compute(singular=None):
    UNIT_POLYNOMIALS.clear();started=time.monotonic()
    basis,euler_span,fields=F.model();actions=R.euler_actions(basis,euler_span,fields)
    original=[{m:k(a) for m,a in row.items()}
              for row in L.reduced_rows(F.coefficient_equations(basis))]
    assert len(original)==128
    point={0:K.one,10:K.one,22:K.one,25:k('-1/4'),17:r/2,41:r,
           45:r/2,42:k(-4)}
    scalar_sub={i:({():point[i]} if i in point else {}) for i in range(56)}
    assert not any(evaluate(eq,scalar_sub,0,{}) for eq in original)
    image=Span();columns=[]
    for i in range(56):
        col={}
        for j,eq in enumerate(original):
            a=K.zero
            for m,c in eq.items():
                if m[0]==i:a+=c*point.get(m[1],K.zero)
                if m[1]==i:a+=c*point.get(m[0],K.zero)
            if a:col[j]=a
        columns.append(col);image.add(col,i)
    family=Span();family_rows=[];field_indices=[]
    for j,action in enumerate(actions):
        row={}
        for i,a in point.items():
            for b,c in action[i].items():add(row,{b:a*k(c)},K.one)
        if family.add(row,j)[0]:family_rows.append(row);field_indices.append(j)
    assert len(family)==7
    assert family.add(point,8)[0];family_rows.append(point)
    dr={17:k('1/2'),41:K.one,45:k('1/2')}
    assert family.add(dr,9)[0];family_rows.append(dr)
    assert len(family)==9 and len(image)==44
    for row in family_rows:
        derivative={}
        for i,a in row.items():add(derivative,columns[i],a)
        assert not derivative
    normals=[]
    for row in image.relations:
        if family.add(row,20+len(normals))[0]:normals.append(row)
    assert len(normals)==3
    affine_rows=[{i:K.one} for i in image.selected]+normals
    assert rank(affine_rows+family_rows)==56
    coords={i:({():point[i]} if i in point else {}) for i in range(56)}
    for j,row in enumerate(affine_rows):
        for i,a in row.items():add(coords[i],{(j,):a},K.one)
    cache={};equations=[evaluate(eq,coords,2,cache) for eq in original]
    assert all(not row.get((),K.zero) for row in equations)
    images=list(range(44));pivots={};residual=[]
    for equation in equations:
        row=equation.copy()
        while True:
            i=next((i for i in images if row.get((i,),K.zero)),None)
            if i is None:
                if row:residual.append(row)
                break
            a=row[i,]
            if i not in pivots:pivots[i]={m:b/a for m,b in row.items()};break
            add(row,pivots[i],-a)
    assert len(pivots)==44 and len(residual)==84
    for i in reversed(images):
        for j in images:
            if i!=j and pivots[j].get((i,),K.zero):add(pivots[j],pivots[i],-pivots[j][i,])
    for i in images:
        del pivots[i][i,]
        assert all(len(m)==2 for m in pivots[i])
    substitutions={i:({(i-44,):K.one} if i>=44 else {}) for i in range(47)}
    jet_data=[];third=None;fourth_witness=[]
    for degree in [2,3,4]:
        cache={}
        substitutions.update({i:{m:-a for m,a in evaluate(pivots[i],substitutions,degree,cache).items()}
                              for i in images})
        cache={};jet=[evaluate(eq,substitutions,degree,cache) for eq in residual]
        space,generators,mons,lookup=jet_span(jet,degree)
        top=list(combinations_with_replacement(range(3),degree))
        zero=all(not space.solve({lookup[m]:K.one})[0] for m in top)
        length=len(mons)-len(space)
        assert length=={2:7,3:10,4:10}[degree] and zero==(degree==4)
        jet_data.append({'order':degree,'length':length,'top_power_zero':zero})
        if degree==3:third=jet
        if degree==4:
            for m in top:
                rem,w=space.solve({lookup[m]:K.one});assert not rem
                reconstruction={}
                for i,a in w.items():add(reconstruction,generators[i][2],a)
                assert reconstruction=={m:K.one}
                fourth_witness.append({'monomial':list(m),'terms':[
                    [generators[i][0],list(generators[i][1]),str(a)]
                    for i,a in sorted(w.items())]})
        print('C3_9 relative jet',degree,'length',length,'top power zero',zero,flush=True)
    residual_four=jet
    assert third==[{m:a for m,a in row.items() if len(m)<=3} for row in residual_four]
    forms,transformed,normal_change,free_basis,socle_polys=compact_model()
    old_space,_,mons,lookup=jet_span(third,3)
    for row in transformed:
        assert not old_space.solve({lookup[m]:a for m,a in row.items()})[0]
    new_space,_,_,_=jet_span(transformed,3)
    assert len(new_space)==len(old_space)==10
    for row in third:
        assert not new_space.solve({lookup[m]:a for m,a in row.items()})[0]
    compact_space,_,mons,lookup=jet_span(forms,3)
    assert len(compact_space)==10
    remainder=Span()
    for i,m in enumerate(free_basis):
        rem,_=compact_space.solve({lookup[m]:K.one});assert remainder.add(rem,i)[0]
    assert len(remainder)==10
    factors=unit_factors()
    nonzero_at_one=all(p(1)!=0 for p in factors)
    if singular:singular_check(singular,residual_four,forms)
    certificate={
      'version':'0.23','date':'2026-12-07',
      'coefficient_field':'Q(r)','general_representative':'Psi(1,1,r,-4)',
      'point':encode(point),'Jacobi_equations':128,'Jacobi_rank':44,
      'G_orbit_dimension':7,'H_orbit_dimension':8,'H_plus_parameter_rank':9,
      'H_group_field_indices':field_indices,'H_scalar_direction':True,
      'family_basis':[encode(row) for row in family_rows],
      'image_coordinate_indices':image.selected,'normal_basis':[encode(row) for row in normals],
      'full_56_direct_sum':True,'image_equations':44,'residual_equations':84,
      'relative_jet_data':jet_data,'fourth_power_membership':fourth_witness,
      'fourth_jet_digest':digest([encode_poly(row) for row in residual_four]),
      'normal_change_old_to_compact':[encode_poly(normal_change[i]) for i in range(3)],
      'compact_generators':[encode_poly(row) for row in forms],
      'additional_generators':'all degree-four monomials in x,y,z',
      'old_and_compact_ideals_equal_mod_fourth_power':True,
      'relative_free_basis':[list(m) for m in free_basis],
      'relative_rank_and_generic_multiplicity':10,'normal_Hilbert_function':[1,3,3,3],
      'nilradical_nilpotence_order':4,'socle_dimension_and_generic_CM_type':3,
      'socle_test_polynomials':[str(p) for p in socle_polys],
      'socle_test_polynomial_gcd':1,
      'spread_open_polynomial_factors':[str(p).replace('x','r').replace('^','**') for p in factors],
      'spread_open_contains_r_equals_one':nonzero_at_one,
      'excluded_r_equals_zero':any(p(0)==0 for p in factors),
      'relative_formal_ring':'C[[H_1,...,H_8,t]][x,y,z]/J_(r0+t)',
      'parameters_must_not_be_frozen':True}
    assert certificate['excluded_r_equals_zero']
    print('C3_9 generic multiplicity 10; compact ring verified; r=1 in spread open:',nonzero_at_one,
          '; elapsed %.2fs'%(time.monotonic()-started),flush=True)
    return certificate


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',metavar='EXECUTABLE')
    args=parser.parse_args();computed=compute(args.singular)
    if args.write:
        CERTIFICATE.write_text(json.dumps(computed,indent=2)+'\n')
        print('WROTE',CERTIFICATE)
    else:
        saved=json.loads(CERTIFICATE.read_text());assert computed==saved,'certificate differs'
        print('PASS fourfold cubic-nine full general local ring')


if __name__=='__main__':main()
