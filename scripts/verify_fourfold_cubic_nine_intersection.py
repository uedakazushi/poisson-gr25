#!/usr/bin/env python3
"""Full seven-jet at the cubic-nine / quartic-ten intersection p_0.

All 56 Euler directions and all 128 intrinsic Jacobi equations are retained.
Only eight directions of the actual H action are split off.  Forty-two image
coordinates are then eliminated to order seven, leaving all six normal
coordinates.  A local standard basis modulo m^8 certifies a dimension bound;
it does NOT identify the full completed ideal or its minimal primes.
"""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import tempfile
import time

import verify_fourfold_R1_membership as R

F,L,P,Q = R.F,R.L,R.P,R.Q
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'fourfold_cubic_nine_intersection.json'
DEGREE = 7


def encode(row):
    return [[list(k) if isinstance(k,tuple) else k,str(v)]
            for k,v in sorted(row.items())]


def digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()


def polynomial(row):
    return '+'.join('('+str(a)+')'+''.join('*x'+str(i) for i in m)
                    for m,a in sorted(row.items())) or '0'


def singular_check(executable, jet):
    source = '''ring R=0,(x0,x1,x2,x3,x4,x5),ds;
ideal I=JET;
int n; ideal G; ideal T; int i;
for(n=1;n<=7;n++) {
  G=std(jet(I,n)+maxideal(n+1));
  print("LENGTH "+string(n)+" "+string(vdim(G)));
}
for(i=1;i<=size(G);i++) {
  if(ord(G[i])<=7) {T=T,jet(G[i],ord(G[i]));}
}
ring S=0,(x0,x1,x2,x3,x4,x5),dp;
ideal T=imap(R,T); ideal U=std(T);
ideal J=x3,x4,x5,x1*x2; ideal V=std(J);
if(size(reduce(U,V))!=0) {ERROR("initial ideal not in asserted radical");}
ideal W=x3^6,x4^2,x5^2,x1^4*x2^3;
if(size(reduce(W,U))!=0) {ERROR("radical witnesses failed");}
if(dim(U)!=2) {ERROR("dimension bound failed");}
print("RADICAL_WITNESSES_PASS");
print("STANDARD_BEGIN"); print(U); print("STANDARD_END");
quit;
'''.replace('JET',','.join(polynomial(row) for row in jet if row))
    with tempfile.TemporaryDirectory(prefix='cubic-nine-intersection-') as temp:
        path=Path(temp)/'check.sing';path.write_text(source)
        run=subprocess.run([executable,'-q',str(path)],text=True,
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True)
    output=run.stdout
    assert ('RADICAL_WITNESSES_PASS' in output
            and 'error' not in output.lower() and '?' not in output), output
    lengths=[1]+[int(line.split()[2]) for line in output.splitlines()
                  if line.startswith('LENGTH ')]
    assert lengths==[1,7,24,56,101,164,235,310], lengths
    standard=output.split('STANDARD_BEGIN\n')[1].split('\nSTANDARD_END')[0].strip()
    return lengths,standard


def verify_actual_families(original, point, hrows):
    # F(t,v)=L0+L10+L22+(-1/4+v)L25-4 L42, with x0=v,x1=t.
    coords={i:({():a} if a else {}) for i,a in
            ((i,point.get(i,Q(0))) for i in range(56))}
    additions={25:{(0,):Q(1)},2:{(1,):Q(-1)},9:{(1,):Q(2)},
      6:{(1,1):Q(-1)},24:{(1,):Q(-1,2),(0,1):Q(2)},
      5:{(1,):Q(1,4),(0,1):Q(-1)},
      4:{(1,1):Q(1,2),(0,1,1):Q(-2)},
      21:{(1,1):Q(1,4),(0,1,1):Q(-1)},
      1:{(1,1,1):Q(-1,4),(0,1,1,1):Q(1)},
      17:{(1,):Q(-4)},41:{(1,):Q(-8)},
      16:{(1,1):Q(-8)},36:{(1,1):Q(-4)},11:{(1,1,1):Q(-4)}}
    for i,row in additions.items():L.accumulate(coords[i],row,1)
    cache={}
    assert not any(R.evaluate(eq,coords,8,cache) for eq in original)
    derivatives=[{i:row.get((j,),Q(0)) for i,row in coords.items()
                  if row.get((j,),Q(0))} for j in range(2)]
    rdir={17:Q(1,2),41:Q(1),45:Q(1,2)}
    assert L.rank(hrows+derivatives)==10
    assert L.rank(hrows+[rdir])==9
    assert L.rank(hrows+derivatives+[rdir])==11
    rcoords={i:{():point.get(i,Q(0)),(0,):rdir.get(i,Q(0))} for i in range(56)}
    cache={}
    assert not any(R.evaluate(eq,rcoords,2,cache) for eq in original)
    return derivatives,rdir


def verify_pfaffian_identity(basis, point, rdir):
    def pfaffian(q):
        def at(i,j):return q[P.pairs.index((i,j))]
        return P.add(P.add(P.mul(at(0,1),at(2,3)),
                           P.mul(at(0,2),at(1,3)),-1),
                     P.mul(at(0,3),at(1,2)))
    q=F.linear_combination(basis,point)
    n=F.linear_combination(basis,rdir)
    constant=pfaffian(q);quadratic=pfaffian(n)
    linear=P.add(P.add(pfaffian(P.badd(q,n)),constant,-1),quadratic,-1)
    a,b,c=[P.variable(i) for i in range(3)]
    square=P.mul(a,a)
    shifted=P.add(b,{P.Z:Q(1,2)},-1)
    expected_constant=P.add({},P.mul(square,a),-3)
    expected_linear=P.add({},P.mul(square,
        P.add(P.mul(a,c),P.mul(shifted,shifted),-1)),Q(3,2))
    assert constant==expected_constant and linear==expected_linear and not quadratic
    return [encode(row) for row in (constant,linear,quadratic)]


def compute(singular):
    started=time.monotonic()
    basis,euler,fields=F.model()
    point={i:Q(str(a)) for i,a in R.cubic(1,1,0,-4).items() if a}
    q=F.linear_combination(basis,point)
    assert not P.sparse_column(P.linearized(q,q))
    image=L.Span();orbit=L.Span();hrows=[];field_indices=[]
    for i,b in enumerate(basis):image.add(P.sparse_column(P.linearized(q,b)),i)
    for i,field in enumerate(fields):
        remainder,row=euler.solve(P.sparse_column(P.lie_derivative(field,q)))
        assert not remainder
        if orbit.add(row,i)[0]:hrows.append(row);field_indices.append(i)
    assert len(orbit)==7
    assert orbit.add(point,8)[0];hrows.append(point)
    assert len(image)==42 and len(orbit)==8
    original=L.reduced_rows(F.coefficient_equations(basis));assert len(original)==128
    c10,rdir=verify_actual_families(original,point,hrows)
    pfaffian=verify_pfaffian_identity(basis,point,rdir)
    normals=c10+[rdir]
    for i,row in enumerate(normals):assert orbit.add(row,10+i)[0]
    for row in image.relations:
        if orbit.add(row,20+len(normals))[0]:normals.append(row)
    assert len(normals)==6
    rows=[{i:Q(1)} for i in image.selected]+normals
    assert L.rank(rows+hrows)==56
    coords={i:({():point[i]} if i in point else {}) for i in range(56)}
    for j,row in enumerate(rows):
        for i,a in row.items():L.accumulate(coords[i],{(j,):a},1)
    cache={};equations=[R.evaluate(eq,coords,2,cache) for eq in original]
    indices=list(range(42));pivots={};residual=[]
    for eq in equations:
        row=eq.copy()
        while True:
            i=next((i for i in indices if row.get((i,),0)),None)
            if i is None:
                if row:residual.append(row)
                break
            a=row[i,]
            if i not in pivots:pivots[i]={m:b/a for m,b in row.items()};break
            L.accumulate(row,pivots[i],-a)
    assert len(pivots)==42 and len(residual)==86
    for i in reversed(indices):
        for j in indices:
            if j!=i and pivots[j].get((i,),0):
                L.accumulate(pivots[j],pivots[i],-pivots[j][i,])
    for i in indices:
        del pivots[i][i,];assert all(len(m)==2 for m in pivots[i])
    substitutions={i:({(i-42,):Q(1)} if i>=42 else {}) for i in range(48)}
    for degree in range(2,DEGREE+1):
        cache={}
        substitutions.update({i:{m:-a for m,a in
            R.evaluate(pivots[i],substitutions,degree,cache).items()} for i in indices})
        print('full cubic-nine intersection: image elimination order',degree,
              'elapsed %.2fs'%(time.monotonic()-started),flush=True)
    cache={};jet=[R.evaluate(eq,substitutions,DEGREE,cache) for eq in residual]
    lengths,standard=singular_check(singular,jet)
    hilbert=[lengths[0]]+[b-a for a,b in zip(lengths,lengths[1:])]
    assert hilbert==[1,6,17,32,45,63,71,75]
    return {
      'version':'0.24','date':'2026-12-07','coefficient_field':'Q',
      'point':'p_0=Psi(1,1,0,-4)','point_Euler_coordinates':encode(point),
      'full_Euler_dimension':56,'full_Jacobi_quadrics':128,'Jacobi_rank':42,
      'full_tangent_dimension':14,'G_orbit_dimension':7,'H_orbit_dimension':8,
      'H_field_indices':field_indices,'H_scalar_direction':True,
      'image_Euler_indices':image.selected,'normal_basis':[encode(r) for r in normals],
      'normal_coordinates':['v (C10 family)','t (C10 family)','r (C3_9 family)',
                            'x3','x4','x5'],
      'full_56_direct_sum':True,'image_equations':42,'residual_equations':86,
      'C10_polynomial_family_full_Jacobi':True,'H_plus_C10_family_rank':10,
      'H_plus_C3_9_family_rank':9,'H_plus_both_family_rank':11,
      'Pfaffian_identity_full_r':'(3/2)*a^2*(r*(a*c-(b-1/2)^2)-2*a)',
      'Pfaffian_coefficients_in_r':pfaffian,
      'normal_jet_degree':7,'normal_quotient_lengths_through_degree_7':lengths,
      'normal_Hilbert_function_through_degree_7':hilbert,
      'seventh_jet_digest':digest([encode(row) for row in jet]),
      'initial_ideal_standard_basis':standard,
      'initial_radical':'(x3,x4,x5,x1*x2)',
      'radical_membership_witnesses':['x3^6','x4^2','x5^2','x1^4*x2^3'],
      'initial_radical_equality_checked':True,'normal_dimension_upper_bound':2,
      'full_local_dimension':10,
      'two_planes_are_only_a_finite_initial_bound':True,
      'full_completed_ideal_determined':False,
      'all_formal_branches_determined':False,
      'scheme_theoretic_component_intersection_determined':False}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular'),metavar='EXECUTABLE')
    args=parser.parse_args()
    if not args.singular:parser.error('Singular is required; specify --singular EXECUTABLE')
    computed=compute(args.singular)
    if args.write:
        CERTIFICATE.write_text(json.dumps(computed,indent=2)+'\n');print('WROTE',CERTIFICATE)
    else:
        assert computed==json.loads(CERTIFICATE.read_text()),'certificate differs'
        print('PASS full cubic-nine intersection dimension and seven-jet')


if __name__=='__main__':main()
