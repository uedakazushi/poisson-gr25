#!/usr/bin/env python3
"""Reduced exhaustion of the rank-four affine-linear locus on Y4.

The 23 components certified here belong to the degree-at-most-one CLOSED
SUBSPACE, not to the full 56-dimensional Poisson scheme.  Three nonzero
modular fibers and the entire unimodular rank-four locus are covered.
Original Jacobi equations are regenerated, and the finite leading-bracket
decompositions are checked by ideal inclusions over Q, not by sampling.
"""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from flint import fmpq as Q
import hashlib
import json
import shutil
import subprocess
import tempfile
import sympy as S

import verify_intrinsic_fourfold as F
import verify_fourfold_affine_components as A
import verify_fourfold_residual as R

L, P = F.L, F.P
ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / 'certificates' / 'fourfold_affine_classification.json'
q = S.Rational
SIMPLE = [
    [-2,q(2,3),-1,-2,1,-q(5,3)],
    [-q(1,8),-q(1,24),q(1,24),-q(1,8),-q(1,24),-q(1,8)],
    [q(13,32),q(1,96),-q(1,32),q(13,32),q(1,32),-q(25,96)],
    [q(7,40),-q(1,120),-q(1,40),q(7,40),q(1,40),-q(11,120)],
    [0,0,0,0,0,0], [0,0,0,0,0,q(1,3)],
    [0,-q(1,12),0,0,0,-q(1,6)],
]
ROTATION_WEIGHTS = [1,0,2,2,1,0]


def decode(row):
    return {i:Q(a) for i,a in row}


def expressions(model):
    xs = S.symbols('x:'+str(model['free_variable_count']))
    equations = [sum(q(a)*S.prod(xs[i] for i in mon) for mon,a in row)
                 for row in model['full_Jacobi_generators']]
    n = len(xs)-6
    pure = [f for f in equations if not (f.free_symbols & set(xs[n:]))]
    mixed = [f for f in equations if f.free_symbols & set(xs[n:])]
    matrix = S.Matrix([[S.diff(f,c) for c in xs[n:]] for f in mixed])
    assert all(S.expand(f-sum(matrix[i,j]*xs[n+j] for j in range(6))) == 0
               for i,f in enumerate(mixed))
    return xs, pure, matrix


def check_base_ideal(singular, name, xs, equations, primes, power=1, length=None):
    def fmt(f):
        return '+'.join('('+str(c)+')'+''.join('*'+str(v)+'^'+str(e)
                         for v,e in zip(xs,m) if e)
                        for m,c in S.Poly(f,*xs).terms()) or '0'
    code = 'ring r=0,('+','.join(map(str,xs))+'),dp;option(redSB);\n'
    code += 'ideal J='+','.join(map(fmt,equations))+';ideal GJ=std(J);\n'
    for i,ideal in enumerate(primes):
        code += 'ideal P'+str(i)+'='+','.join(map(fmt,ideal))+';\n'
    code += 'ideal R=P0;\n'
    for i in range(1,len(primes)):
        code += 'R=intersect(R,P'+str(i)+');\n'
    code += 'R=std(R);\nif(size(reduce(GJ,R))!=0){print("FAIL_J_IN_R");exit;}\n'
    code += 'int k;for(k=1;k<=size(R);k++){if(reduce(R[k]^'+str(power)+',GJ)!=0){print("FAIL_RADICAL_POWER");exit;}}\n'
    if length is not None:
        code += 'if(vdim(GJ)!='+str(length)+'){print("FAIL_LENGTH");exit;}\n'
    code += 'print("PASS_'+name+'");exit;\n'
    with tempfile.TemporaryDirectory(prefix='poisson-affine-') as tmp:
        path=Path(tmp)/'verify.sing';path.write_text(code)
        result=subprocess.run([singular,'-q',str(path)],capture_output=True,text=True,timeout=90)
    output=result.stdout+result.stderr
    assert result.returncode==0 and 'PASS_'+name in output, output
    assert not any(token in output.lower() for token in ['error','fail_','not defined']), output
    return {'geometric_prime_count':len(primes), 'radical_generator_power':power,
            'original_ideal_is_radical':power==1,
            'verification_source_sha256':hashlib.sha256(code.encode()).hexdigest()}


def tensor(basis, model, values):
    row=decode(model['origin_Euler_coordinates'])
    for value,direction in zip(values,model['free_direction_Euler_coordinates']):
        L.accumulate(row,decode(direction),Q(str(value)))
    return row,F.linear_combination(basis,row)


def sample_with_constants(basis, fields, model, pure_values):
    row,bivector=tensor(basis,model,pure_values)
    constant=L.Span()
    for i in A.CONSTANT:
        constant.add(P.sparse_column(P.linearized(bivector,basis[i])),i)
    for k,correction in enumerate(constant.relations):
        L.accumulate(row,correction,k+1)
    bivector=F.linear_combination(basis,row)
    assert not any(P.linearized(bivector,bivector))
    derivative=L.Span()
    for i,b in enumerate(basis):derivative.add(P.sparse_column(P.linearized(bivector,b)),i)
    orbit=[P.sparse_column(P.lie_derivative(v,bivector)) for v in fields]
    return {'Euler_coordinates':F.encode(row), 'Poisson_rank':4 if R.pfaffian(bivector) else 2,
            'constant_fiber_dimension':len(constant.relations),
            'sample_full_tangent_dimension':56-len(derivative),
            'sample_G_orbit_dimension':L.rank(orbit),
            'sample_H_orbit_dimension':L.rank(orbit+[P.sparse_column(bivector)])}


def simple_fiber(singular,basis,fields,model):
    variables,equations,matrix=expressions(model);xs=variables[:6]
    primes=[]
    for index,point in enumerate(SIMPLE):
        primes.append([x-a for x,a in zip(xs,point)])
        if index<4:
            p=point;z=xs[4]
            primes.append([xs[1]-p[1],xs[5]-p[5],z*z+p[4]*z+p[4]**2,
                           xs[0]-p[0]*z/p[4],xs[2]+p[2]*(z/p[4]+1),
                           xs[3]+p[3]*(z/p[4]+1)])
    result=check_base_ideal(singular,'simple',xs,equations,primes,length=15)
    samples=[]
    for index,point in enumerate(SIMPLE):
        assert matrix.subs(dict(zip(xs,point))).rank()==3
        _,bivector=tensor(basis,model,point)
        assert A.reflection(bivector)==bivector
        samples.append(sample_with_constants(basis,fields,model,point))
    weights=[0,1,2,0,0,0]
    for direction,expected in zip(A.SIMPLE_DIRECTIONS,ROTATION_WEIGHTS):
        bivector=F.linear_combination(basis,direction)
        actual={(sum(a*b for a,b in zip(m,weights))-weights[i]-weights[j])%3
                for i,j in F.PAIRS for m in P.entry(bivector,i,j)}
        assert actual=={expected}
    assert [s['Poisson_rank'] for s in samples]==[4,4,4,4,2,4,4]
    assert [s['constant_fiber_dimension'] for s in samples]==[3]*7
    result.update({'geometric_point_count':15,'full_fixed_fiber':'disjoint union of 15 reduced A3',
                   'S3_orbit_sizes':[3,3,3,3,1,1,1],
                   'rational_orbit_representatives':[[str(a) for a in p] for p in SIMPLE],
                   'sample_data':samples,'rank_four_saturated_component_count':6,
                   'rank_four_saturated_component_dimensions':[7]*6})
    return result


def double_fiber(singular,basis,fields,model):
    variables,equations,matrix=expressions(model);x=variables[:6];t=S.Symbol('t')
    primes=[
        [x[1],x[2]+q(1,3),x[3]-q(1,3),x[4],x[5]],
        [x[0],x[1],x[3]-q(1,3),x[4],x[5]],
        [x[0]+x[1]**2/2,x[2]+q(4,3),x[3]+q(2,3),x[4],x[5]],
        [x[1],x[2]+q(1,3),x[3]+q(1,6),x[4],x[5]],
        [x[0],x[1],x[2]-2*x[3],x[4],x[5]],
        [x[0],x[1],x[2]-q(1,6),x[3]-q(1,12),x[5]],
        [x[0],x[1],x[2]-q(1,6),x[3]-q(1,3),x[5]],
        [x[0]-q(27,2)*x[1]**2,x[2]+q(8,27),x[3]-q(2,27),
         x[4]+q(54,25)*x[5]**2,729*x[1]*x[5]-20],
        [x[0],x[1],x[2]-q(4,15),x[3]-q(2,15),x[4]-10*x[5]**2],
    ]
    curves=[
        [t,0,-q(1,3),q(1,3),0,0], [0,0,t,q(1,3),0,0],
        [-t*t/2,t,-q(4,3),-q(2,3),0,0], [t,0,-q(1,3),-q(1,6),0,0],
        [0,0,2*t,t,0,0], [0,0,q(1,6),q(1,12),t,0],
        [0,0,q(1,6),q(1,3),t,0],
        [q(27,2)*(q(20,729)/t)**2,q(20,729)/t,-q(8,27),q(2,27),-q(54,25)*t*t,t],
        [0,0,q(4,15),q(2,15),10*t*t,t],
    ]
    result=check_base_ideal(singular,'double',x,equations,primes)
    expected=[[],[-q(5,6),q(2,3)],[],[],[-q(4,15),q(1,3),q(4,3)],[],[],[],[]]
    records=[];special=set();samples=[]
    for i,curve in enumerate(curves):
        sub=dict(zip(x,curve));assert all(S.cancel(f.subs(sub,simultaneous=True))==0 for f in primes[i])
        mat=matrix.subs(sub,simultaneous=True)
        minors=[S.fraction(S.factor(mat[:,cols].det()))[0] for cols in combinations(range(6),3)]
        gcd=S.Poly(S.gcd_list(minors),t).monic().as_expr()
        roots=sorted(S.solve(gcd,t))
        if i==7:roots=[a for a in roots if a!=0]
        assert roots==sorted(expected[i])
        for value in roots:
            assert mat.subs(t,value).rank()==2
            special.add(tuple(S.sympify(a).subs(t,value) for a in curve))
        samples.append(sample_with_constants(basis,fields,model,[S.sympify(a).subs(t,1) for a in curve]))
        records.append({'coordinates':list(map(str,curve)),'parameter_domain':'Gm' if i==7 else 'A1',
                        'maximal_minor_gcd':str(gcd),'jump_parameters':list(map(str,roots))})
    assert len(special)==4
    vertical=[sample_with_constants(basis,fields,model,p) for p in sorted(special)]
    assert [a['Poisson_rank'] for a in samples]==[4,4,4,4,2,4,4,4,4]
    assert all(a['Poisson_rank']==4 and a['constant_fiber_dimension']==4 for a in vertical)
    # The entire horizontal rank-two branch is a fixed-factor linear space.
    factor_rows=[{43:q(1,3)},{19:q(1,2),35:2,48:1},{44:1},{45:1},{55:1}]
    assert not R.pfaffian_equations([F.linear_combination(basis,{i:Q(str(a)) for i,a in r.items()}) for r in factor_rows])
    result.update({'curves':records,'horizontal_sample_data':samples,'vertical_sample_data':vertical,
                   'reduced_fixed_fiber_component_count':13,'fixed_component_dimensions':[4]*13,
                   'rank_four_saturated_component_count':12,'rank_four_saturated_component_dimensions':[7]*12,
                   'full_fixed_fiber_reducedness_not_asserted':True})
    return result


def cube_fiber(singular,basis,fields,model):
    variables,equations,matrix=expressions(model);x=variables[:7]
    primes=[[x[0],x[2],x[3],x[4],x[6]+q(1,6)],[x[0],x[1],x[2],x[3]]]
    result=check_base_ideal(singular,'cube',x,equations,primes,power=5)
    a,b,r,s,t=S.symbols('a b r s t')
    first=[0,a,0,0,0,b,-q(1,6)]
    second=[0,0,0,0,r,s,t]
    ma=matrix.subs(dict(zip(x,first)),simultaneous=True)
    assert ma==S.Matrix([[3*a+q(5,2),0,0,0,0,0],[6*b,0,2-3*a,0,0,0],[0,q(3,2),-3*b,0,3*a,0]])
    mb=matrix.subs(dict(zip(x,second)),simultaneous=True)
    assert mb[:,3:]==S.zeros(3,3)
    delta=36*r*s+9*t*t-4
    assert S.expand(mb[:,:3].det()-2*delta)==0
    minors=[mb.extract(ii,jj).det() for ii in combinations(range(3),2) for jj in combinations(range(3),2)]
    assert list(S.groebner(minors,r,s,t))==[1]
    values=[[0,1,0,0,0,2,-q(1,6)],[0,0,0,0,1,2,3],
            [0,q(2,3),0,0,0,1,-q(1,6)],[0,-q(5,6),0,0,0,1,-q(1,6)],
            [0,0,0,0,1,q(1,12),q(1,3)]]
    samples=[sample_with_constants(basis,fields,model,p) for p in values]
    assert [d['Poisson_rank'] for d in samples]==[4,2,4,4,4]
    assert [d['constant_fiber_dimension'] for d in samples]==[3,3,4,4,4]
    assert not R.pfaffian_equations([basis[i] for i in [48,50,51,52,53,54,55]])
    result.update({'reduced_fixed_fiber_component_count':5,'fixed_component_dimensions':[5,6,5,5,6],
                   'plane_jump_parameters':['2/3','-5/6'],'three_space_jump_quadric':str(delta),
                   'sample_data':samples,'rank_four_saturated_component_count':4,
                   'rank_four_saturated_component_dimensions':[7,7,7,8],
                   'full_fixed_fiber_reducedness_not_asserted':True})
    return result


def zero_rank_four(basis,fields,model):
    rows=list(map(decode,model['free_direction_Euler_coordinates']))
    polys=[F.linear_combination(basis,row) for row in rows]
    nonconstant={}
    for i,j in combinations_with_replacement(range(len(polys)),2):
        pf=R.pfaffian(polys[i],None if i==j else polys[j])
        for monomial,c in pf.items():
            if monomial!=P.Z:nonconstant.setdefault(monomial,{})[i,j]=c
    assert L.reduced_rows(F.coefficient_equations(polys))==L.reduced_rows(list(nonconstant.values()))
    factor_bases=[]
    for v in [[1,0,0,0],[0,1,0,0],[1,0,0,1]]:
        matrix=L.Span()
        for j in A.LINEAR:
            col={('div',i):row[P.Z] for i,row in enumerate(A.divergence(basis[j])) if row}
            for i,k,l in combinations(range(4),3):
                rr={};L.accumulate(rr,P.entry(basis[j],k,l),v[i])
                L.accumulate(rr,P.entry(basis[j],i,l),-v[k]);L.accumulate(rr,P.entry(basis[j],i,k),v[l])
                for m,c in rr.items():col['factor',i,k,l,m]=c
            matrix.add(col,j)
        factor_bases.append(matrix.relations)
    assert factor_bases==[[{48:Q(1)},{50:Q(1)},{51:Q(1)}],
                          [{48:Q(1),35:Q(2),19:Q(1,2)}],[]]
    selected=factor_bases[0]+[{i:Q(1)} for i in A.CONSTANT]
    equations=L.reduced_rows(F.coefficient_equations([F.linear_combination(basis,r) for r in selected]))
    expected=[{(0,4):Q(1),(1,3):Q(-1)}, {(0,5):Q(1),(2,3):Q(-1)},
              {(1,5):Q(1),(2,4):Q(-1)}]
    assert equations==L.reduced_rows(expected)
    double=factor_bases[1]+[{i:Q(1)} for i in A.CONSTANT]
    eq=L.reduced_rows(F.coefficient_equations([F.linear_combination(basis,r) for r in double]))
    assert eq==[{(0,1):Q(1)},{(0,4):Q(1)},{(0,5):Q(1)}]
    assert not R.pfaffian_equations([F.linear_combination(basis,r) for r in [double[i] for i in [0,2,3,6]]])
    row={48:Q(1),50:Q(2),51:Q(3),42:Q(1),44:Q(2),45:Q(3),53:Q(1),54:Q(2),55:Q(3)}
    bivector=F.linear_combination(basis,row)
    assert R.pfaffian(bivector)=={P.Z:Q(2)}
    tangent_rows=[{48:1,42:1},{50:1,44:1},{51:1,45:1},{42:1,44:2,45:3},
                  {53:1},{54:1},{55:1}]
    columns=[P.sparse_column(F.linear_combination(basis,r)) for r in tangent_rows]
    columns += [P.sparse_column(P.lie_derivative(v,bivector)) for v in fields]
    assert L.rank(columns)==8
    u,v,w=S.symbols('u v w')
    coefficient=S.Matrix([[-w,2*v,0],[u,0,v],[0,2*u,w]])
    assert coefficient.det()==0
    minors=[coefficient.extract(ii,jj).det() for ii in combinations(range(3),2) for jj in combinations(range(3),2)]
    gb=S.groebner(minors,u,v,w)
    assert all(gb.reduce(a*a)[1]==0 for a in [u,v,w])
    return {'Jacobi_equals_nonconstant_Pfaffian_coefficients':True,
            'factor_linear_space_dimensions':[3,1,0],
            'cube_factor_model':'rank([[u,v,w],[c0,c1,c2]]) <= 1, with c3,c4,c5 free',
            'fixed_model_dimension':7,'saturated_dimension':8,
            'rank_four_locus_irreducible':True,'sample_Euler_coordinates':F.encode(row),
            'not_certified_as_a_full_Poisson_component':True}


def compute(singular):
    basis,span,fields=F.model()
    models={m['modular_type']:m for m in A.modular_models(basis)}
    simple=simple_fiber(singular,basis,fields,models['simple'])
    double=double_fiber(singular,basis,fields,models['double'])
    cube=cube_fiber(singular,basis,fields,models['cube'])
    zero=zero_rank_four(basis,fields,models['zero'])
    return {'date':'2026-12-07','version':'v0.21','field':'Q',
            'simple':simple,'double':double,'cube':cube,'zero_rank_four':zero,
            'affine_rank_four_reduced_component_count':23,
            'affine_rank_four_component_dimensions':[8,8]+[7]*21,
            'new_full_Poisson_components_claimed_by_this_verifier':0,
            'full_component_membership_verified_separately':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--singular',default=shutil.which('Singular'))
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    if not args.singular:parser.error('Use --singular /path/to/Singular')
    result=compute(args.singular)
    if args.write:CERT.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERT.read_text()),'certificate mismatch'
    print('PASS: all affine rank-four structures; exactly 23 reduced affine components, not 23 full Poisson components.')
