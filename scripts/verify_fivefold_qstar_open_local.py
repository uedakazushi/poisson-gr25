#!/usr/bin/env python3
"""Full ten-normal Kuranishi five-jets and genuine initial constraints.

2026-12-10 / v0.50. Reconstruct all126 Jacobi directions, remove104 image
variables by the formal implicit-function recursion, and close the entire
obstruction ideal in Q[n0,...,n9]/m^6. This determines every initial relation
of degree<=5. Their ideal has generators14/12/5/9 in degrees2/3/4/5, one
4-dimensional reduced generic support and three smaller supports. The
initial ideal of the full formal ring is NOT identified from finite jets.
Three actual Euler curves tangent toN6 are checked in every Jacobi order.
Their exhaustion and the degree-one necessary cone prove the full local
dimension bound15 by the manuscript's equivariant multiplicity argument.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_open as O

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_open_local.json'
P,V,L,Q=O.P,O.V,O.L,O.Q
R=flint.fmpq_mpoly_ctx.get(tuple('n'+str(i) for i in range(10)))
N=R.gens()


def digest_rows(rows):
    payload=[(str(k),[(list(map(int,m)),str(c)) for m,c in sorted(p.to_dict().items())])
             for k,p in sorted(rows.items(),key=lambda item:str(item[0]))]
    return sha256(json.dumps(payload,separators=(',',':')).encode()).hexdigest()


def image_projection(column,derivative):
    """The same rational splitting, extended coefficientwise to polynomials."""
    vector=column.copy();lift={}
    for key,(old,old_lift) in sorted(derivative.pivots.items()):
        coefficient=vector.get(key,0)
        if coefficient:
            L.accumulate(vector,old,-coefficient)
            L.accumulate(lift,old_lift,coefficient)
    return vector,lift


def kuranishi_jets(E):
    p=V.combine(O.AFFINE_POINT,E);derivative=L.Span()
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(p,e)),i)
    assert len(derivative)==104
    assert all(not any(P.linearized(p,V.combine(row,E))) for row in O.NORMAL)
    row1={}
    for n,row in zip(N,O.NORMAL):L.accumulate(row1,row,n)
    rows={1:row1};tensors={1:V.combine(row1,E)};obstructions={};checks=[]
    for degree in range(2,6):
        raw={}
        for i in range(1,degree//2+1):
            j=degree-i
            L.accumulate(raw,P.sparse_column(P.linearized(tensors[i],tensors[j])),
                         Q(1,2) if i==j else Q(1))
        remainder,lift=image_projection(raw,derivative)
        rows[degree]={i:-c for i,c in lift.items()}
        tensors[degree]=V.combine(rows[degree],E)
        reconstructed=raw.copy()
        L.accumulate(reconstructed,P.sparse_column(P.linearized(p,tensors[degree])),1)
        assert reconstructed==remainder
        assert all(sum(m)==degree for p in remainder.values() for m in p.to_dict())
        obstructions[degree]=remainder
        checks.append({'degree':degree,'image_Euler_terms':sum(len(p) for p in rows[degree].values()),
                       'obstruction_rows':len(remainder),'obstruction_terms':sum(len(p) for p in remainder.values()),
                       'image_sha256':digest_rows(rows[degree]),'obstruction_sha256':digest_rows(remainder)})
    return obstructions,{'full_derivative_rank':len(derivative),'image_Euler_indices':derivative.selected,
                         'degree_checks':checks}


class JetSpan:
    """Exact row reduction ordered by increasing total degree, then exponent.

    Keep only degree<=5. Closing the vector space under multiplication by
    all variables is exactly the ideal image in the finite quotient R/m^6.
    No Laurent divisions or coefficient-field specializations are used.
    """
    def __init__(self):self.pivots={};self.queue=[]
    def add(self,vector):
        vector=vector.copy()
        while vector:
            key=min(vector);coefficient=vector[key]
            if key not in self.pivots:
                row={m:c/coefficient for m,c in vector.items()}
                self.pivots[key]=row;self.queue.append(row);return
            L.accumulate(vector,self.pivots[key],-coefficient)


def monomials(degree):
    for sequence in combinations_with_replacement(range(10),degree):
        m=[0]*10
        for i in sequence:m[i]+=1
        yield tuple(m)


def initial_generators():
    n=N
    q=[n[0]*n[1],n[0]*n[2],n[0]*n[4],4*n[0]*n[5]+4*n[2]**2+n[2]*n[4],
       2*n[0]*n[6]+n[3]*n[4],2*n[0]*n[9]-3*n[4]*n[5],
       n[1]*n[2],n[1]*n[3],n[1]*n[6],n[1]*n[8],n[3]*(2*n[2]-n[4]),
       n[5]*(2*n[2]+3*n[4]),(4*n[2]+n[4])*n[6]-4*n[3]*n[5],
       (2*n[2]+n[4])*n[8]-2*n[3]*n[9]+2*n[5]*n[6]]
    c=[n[0]*n[3]*n[6],n[1]*n[5]*n[9],n[0]*n[6]*n[9],n[4]**2*n[9],
       64*n[2]**3+n[4]**3,3*n[5]**2*n[9]-2*n[2]*n[9]**2,n[1]*n[4]**2,
       n[0]**2*n[7]-2*n[0]*n[3]*n[8],n[2]**2*n[9],n[0]*n[6]**2,
       n[0]*n[5]*n[9],n[0]*n[9]**2]
    d=[n[3]**2*n[6]*n[8],n[3]**3*n[6],n[2]**3*n[7],n[1]*n[4]*n[9]**2,
       2*n[3]**3*n[8]-n[0]*n[3]**2*n[7]]
    e=[n[1]**2*n[4]*n[7]*n[9],n[1]**2*n[7]*n[9]**2,n[3]*n[6]**3*n[8],
       n[2]*n[6]**3*n[9],n[3]**2*n[6]*n[9]**2,n[1]**2*n[9]**3,
       n[2]*n[6]**2*n[9]**2,n[5]**4*n[8],n[1]*n[9]**4]
    return {2:q,3:c,4:d,5:e}


def initial_certificate(obstructions):
    polynomials={}
    for row in obstructions.values():L.accumulate(polynomials,row,1)
    span=JetSpan()
    for p in polynomials.values():span.add({(int(sum(m)),tuple(map(int,m))):c for m,c in p.to_dict().items()})
    index=0
    while index<len(span.queue):
        row=span.queue[index];index+=1
        if min(row)[0]==5:continue
        for i in range(10):
            product={}
            for (degree,m),coefficient in row.items():
                if degree==5:continue
                mm=list(m);mm[i]+=1;product[degree+1,tuple(mm)]=coefficient
            span.add(product)
    leading={d:[] for d in range(2,6)}
    for key,row in span.pivots.items():
        degree=key[0]
        leading[degree].append({m:c for (d,m),c in row.items() if d==degree})
    expected=initial_generators();ranks=[];generator_counts=[]
    for degree,rows in leading.items():
        calculated=L.Span()
        for i,row in enumerate(rows):calculated.add(row,i)
        proposed=L.Span();index=0
        for gd,generators in expected.items():
            if gd>degree:continue
            for p in generators:
                for n in monomials(degree-gd):
                    proposed.add({tuple(a+b for a,b in zip(m,n)):c for m,c in p.to_dict().items()},index);index+=1
        assert len(calculated)==len(proposed)
        assert all(not proposed.solve(row)[0] for row in rows)
        assert all(not calculated.solve(row)[0] for row,_ in proposed.pivots.values())
        ranks.append(len(calculated));generator_counts.append(len(expected[degree]))
    assert ranks==[14,126,546,1743] and len(span.pivots)==2429
    return expected,{'jet_quotient_order':6,'all_ideal_multiples_closed':True,
                     'ideal_vector_space_dimension_mod_m6':2429,
                     'initial_degree_2_to_5_vector_space_dimensions':ranks,
                     'generators_by_degree':{str(d):list(map(str,row)) for d,row in expected.items()},
                     'generator_counts_degree_2_to_5':generator_counts,
                     'jet_Hilbert_function_degree_0_to_5':[1,10,41,94,169,259],
                     'full_formal_ideal_or_full_tangent_cone_identified':False}


def support_certificate(generators):
    n=S.symbols('n0:10');polynomials=[S.sympify(str(p)) for row in generators.values() for p in row]
    primes=[
        [n[i] for i in [0,2,3,4,6,8,9]],
        [n[i] for i in [0,1,3,5,7,8,9]]+[4*n[2]+n[4]],
        [n[i] for i in [1,2,4,5,6,9]]+[n[0]*n[7]-2*n[3]*n[8]],
        [n[i] for i in range(6)],
    ]
    for ideal in primes:
        gb=S.groebner(ideal,*n,order='grevlex',domain=S.QQ)
        assert all(not gb.reduce(p)[1] for p in polynomials)
    # Exact localization along the only maximal-dimensional support.
    z=S.Symbol('localization_inverse');unit=n[6]*n[8]*n[9]
    gb=S.groebner(polynomials+[z*unit-1],z,*n,order='lex',domain=S.QQ)
    assert all(not gb.reduce(n[i])[1] for i in range(6))
    linear=S.groebner([n[i] for i in range(6)]+[z*unit-1],z,*n,order='lex',domain=S.QQ)
    assert gb.polys==linear.polys
    return {'reduced_support_prime_ideals':[list(map(str,ideal)) for ideal in primes],
            'support_dimensions':[3,2,3,4],
            'reverse_support_inclusion':'seven-plane case proof in prop:fivefold-qstar-open-fifth-cone',
            'unique_highest_dimensional_support':'n0=n1=n2=n3=n4=n5=0',
            'localizing_polynomial':str(unit),'localized_ideal_is_linear':True,
            'dimension':4,'highest_dimensional_degree':1,
            'claim_scope':'necessary initial ideal; lower supports need not be actual formal branches'}


def actual_curves(E,lie):
    C=flint.fmpq_mpoly_ctx.get(('a','u'));a,u=C.gens()
    row={i:C.constant(c) for i,c in O.AFFINE_POINT.items()}
    coefficients={
        1:{114:1,53:1,51:-1},
        2:{44:a-1,92:a,29:-a,81:2*a},
        3:{72:-(a+1)/2,14:(a+1)/2,42:(1-3*a)/2,47:-2*a},
        4:{40:(9*a*a-4*a-1)/4,26:(a*a+4*a-1)/4,
           71:(-7*a*a+4*a-1)/4,38:(7*a*a-4*a+1)/4},
        5:{11:-a*(a+1)},6:{6:(13*a*a-5*a)/4},
    }
    for degree,values in coefficients.items():L.accumulate(row,values,u**degree)
    equation=a*(a-1)*(2*a-1)
    jacobi=P.linearized(V.combine(row,E),V.combine(row,E))
    assert all(not(c%equation) for poly in jacobi for c in poly.values())
    cases=[]
    for value,expected in [(Q(1),[16,13,13]),(Q(0),[15,13,13]),(Q(1,2),[15,13,13])]:
        pt={i:c(value,1) for i,c in row.items() if c(value,1)}
        tensor=V.combine(pt,E);assert not any(P.linearized(tensor,tensor))
        _,dc=O.compact_rank([P.sparse_column(P.linearized(tensor,e)) for e in E])
        orbit=[P.sparse_column(P.lie_derivative(f,tensor)) for f in lie]
        _,gc=O.compact_rank(orbit);_,hc=O.compact_rank(orbit+[P.sparse_column(tensor)])
        assert [126-dc['rank'],gc['rank'],hc['rank']]==expected
        cases.append({'a':str(value),'tangent_G_H':expected,'Jacobi':dc,'G':gc,'H':hc,
                      'Euler_u1':O.G.encode(pt)})
    return {'parameter_equation':str(equation),'Euler_row':{str(i):str(c) for i,c in row.items()},
            'all_Jacobi_coefficients_vanish_mod_parameter_equation':True,
            'all_three_origin_tangents':'N6','regular_witness_not_claimed_from_tangent_rank_alone':True,
            'u1_cases':cases}


def equivariant_curve_exhaustion(E):
    t,s=S.symbols('t s',nonzero=True)
    gt=S.diag(1,t**2,1/t,1,t**-2)
    ht=S.diag(s,s,1,1/s,1/s)
    weights=[]
    for i in range(126):
        first=O.G.A.pullback(gt,{i:S.Integer(1)},1/t)
        second=O.G.A.pullback(ht,{i:S.Integer(1)},S.Integer(1))
        assert set(first)==set(second)=={i}
        wt=int(S.expand_power_base(first[i],force=True).as_powers_dict().get(t,0))
        ws=2+int(S.expand_power_base(second[i],force=True).as_powers_dict().get(s,0))
        weights.append((wt,ws))
    normal_weights=[(0,2),(4,4),(-1,1),(2,2),(-1,1),(-2,0),(1,1),(2,0),(0,0),(-3,-1)]
    for row,expected in zip(O.NORMAL,normal_weights):assert {weights[i] for i in row}=={expected}
    assert {weights[i] for i in O.AFFINE_POINT}=={(0,0)}
    diagonal=[(i,a) for i,(a,b) in enumerate(weights) if a==b and a>0]
    assert max(k for i,k in diagonal)==6
    allowed=[(i,a) for i,(a,b) in enumerate(normal_weights) if a==b and a>0]
    assert allowed==[(1,4),(3,2),(6,1)]
    C=flint.fmpq_mpoly_ctx.get(('a','b'));a,b=C.gens()
    p=V.combine(O.AFFINE_POINT,E);derivative=L.Span()
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(p,e)),i)
    rows={1:O.NORMAL[6]};tensors={1:V.combine(rows[1],E)};obstructions=[]
    degrees=[]
    for degree in range(2,7):
        raw={}
        for i in range(1,degree//2+1):
            j=degree-i
            L.accumulate(raw,P.sparse_column(P.linearized(tensors[i],tensors[j])),Q(1,2) if i==j else Q(1))
        remainder,lift=image_projection(raw,derivative);row={i:-c for i,c in lift.items()}
        if degree==2:L.accumulate(row,O.NORMAL[3],a)
        if degree==4:L.accumulate(row,O.NORMAL[1],b)
        assert all(weights[i]==(degree,degree) for i in row)
        rows[degree]=row;tensors[degree]=V.combine(row,E)
        obstructions.extend(S.sympify(str(c)) for c in remainder.values())
        degrees.append({'degree':degree,'remainder_rows':len(remainder),'image_rows':len(row)})
    aa,bb=S.symbols('a b')
    expected=[4*bb+7*aa**2-4*aa+1,aa*(aa-1)*(2*aa-1)]
    assert S.groebner(obstructions,aa,bb,domain=S.QQ).polys==S.groebner(expected,aa,bb,domain=S.QQ).polys
    return {'full_Euler_joint_weights':list(map(list,weights)),
            'normal_joint_weights':list(map(list,normal_weights)),
            'positive_diagonal_Euler_weights':list(map(list,diagonal)),'largest_curve_degree':6,
            'only_allowed_normal_terms':['n6=u','n3=a*u^2','n1=b*u^4'],
            'forced_parameter_ideal':list(map(str,expected)),
            'all_three_solutions':[['1','-1'],['0','-1/4'],['1/2','-3/16']],
            'recursive_degree_checks':degrees,
            'scope':'all T2-equivariant formal curves with these normal coordinates and tangent N6'}


def first_curve_local_bound(E,lie,curves):
    case=curves['u1_cases'][0]
    point={int(i):Q(c) for i,c in case['Euler_u1']};p=V.combine(point,E)
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    derivative=L.Span()
    for i,e in enumerate(E):derivative.add(P.sparse_column(P.linearized(p,e)),i)
    orbit=L.Span()
    for i,f in enumerate(lie):
        rem,row=coordinates.solve(P.sparse_column(P.lie_derivative(f,p)));assert not rem
        orbit.add(row,i)
    orbit.add(point,15);assert len(orbit)==13
    normals=[]
    for row in derivative.relations:
        if orbit.add(row,16+len(normals))[0]:normals.append(row)
    assert len(normals)==3
    tensors=[V.combine(row,E) for row in normals];raw={}
    for i,j in combinations_with_replacement(range(3),2):
        remainder,_=derivative.solve(P.sparse_column(P.linearized(tensors[i],tensors[j])))
        for key,c in remainder.items():raw.setdefault(key,{})[i,j]=c*(Q(1,2) if i==j else Q(1))
    basis=L.reduced_rows(list(raw.values()));assert len(basis)==1
    x=S.symbols('x0:3')
    polynomial=S.expand(sum(S.Rational(str(c))*x[i]*x[j] for (i,j),c in basis[0].items()))
    expected=x[2]*(x[0]-2*x[2])
    assert S.Poly(polynomial,*x).monic()==S.Poly(expected,*x).monic()
    return {'Euler_normal_basis':list(map(O.G.encode,normals)),
            'quadratic_obstruction_space_dimension':1,'quadratic_generator':str(expected),
            'full_tangent_dimension':16,'full_H_orbit_dimension':13,
            'full_local_dimension_upper_bound':15,
            'method':'13 orbit directions plus dimension2 quadratic obstruction hypersurface'}


def compute():
    E,_,_,lie=O.G.C.C.chart_model();obstructions,recursion=kuranishi_jets(E)
    generators,initial=initial_certificate(obstructions)
    curves=actual_curves(E,lie)
    return {'version':'0.50','date':'2026-12-10','base_Euler':O.G.encode(O.AFFINE_POINT),
            'formal_recursion':recursion,'initial_ideal_through_degree_five':initial,
            'necessary_support':support_certificate(generators),'actual_N6_curves':curves,
            'equivariant_curve_exhaustion':equivariant_curve_exhaustion(E),
            'first_curve_local_bound':first_curve_local_bound(E,lie,curves),
            'full_open_point_local_dimension_upper_bound_by_manuscript':15,
            'scope':'all126 directions; exact finite-jet initial constraints and actual curves, not a full local ring decomposition'}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full126 Kuranishi five-jets; complete low initial generators14/12/5/9; necessary cone4/degree1; all equivariant N6 curves exhausted; every nonzero curve point has localdim<=15.')


if __name__=='__main__':main()
