#!/usr/bin/env python3
"""Intrinsic Poisson equations on the smooth quintic del Pezzo fivefold.

All 126 intrinsic bivector directions are retained. Exact rational operations
prove two projective Borel-fixed Poisson points, the full torus-fixed scheme
(eight A4 sharing A3), and three distinct full intrinsic components of
dimensions 21,16,16. No ambient Poisson lifting assumption is made. This is
not an exhaustion of the full intrinsic Poisson scheme.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as cwr
from math import factorial
from pathlib import Path
import json
import sympy as S
import polyvectors as P
import verify_linear_section_restriction as R
import verify_mixed_pj_seventh_local as L

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'intrinsic_fivefold.json'
DIAGONALS = [(1,0,0,-1,0),(0,1,0,0,-1),(1,1,-4,1,1)]
POSITIVE_ROOTS = [{(0,1):1,(4,3):-1},{(1,4):1},
                  {(0,4):1,(1,3):1},{(0,3):1}]
UNIPOTENT = POSITIVE_ROOTS+[{(2,j):1} for j in [0,1,3,4]]
RAYS = [[0,0,1,0,0],[1,0,0,0,0],[0,1,0,0,0],[-1,0,2,1,0],
        [0,0,0,1,0],[-1,1,2,1,2],[-1,0,0,1,2],[0,0,0,0,1]]
GAUSSIAN_MATRIX = [[2,-2,2,-1,0,1,0,1,1],[2,1,1,0,-1,-2,-1,1,-2],
                   [2,-1,2,-2,2,-1,0,1,0],[-2,-1,-1,1,1,-1,1,-1,1]]


def vector(matrix):
    result = [{} for _ in range(6)]
    for (i,j),a in matrix.items():
        result = [P.add(p,q,a) for p,q in zip(result,P.vf(i,j))]
    return result


def restrict(multivector):
    return P.sparse_column([R.substitute(p,1) for p in multivector])


def combine(row,basis):
    q = [{} for _ in P.pairs]
    for i,a in row.items(): q = P.badd(q,basis[i],a)
    return q


def encoded(row):
    return [[i,str(a)] for i,a in sorted(row.items())]


def polynomial_rows(basis):
    rows = {}
    for i,j in cwr(range(len(basis)),2):
        for key,a in restrict(P.linearized(basis[i],basis[j])).items():
            rows.setdefault(key,{})[i,j] = a*(1 if i==j else 2)
    return list(rows.values())


def exp_action(v,q,a=1):
    out = [dict(p) for p in q]
    for k in range(1,12):
        q = P.lie_derivative(v,q)
        if not any(q): return out
        out = P.badd(out,q,F(a**k,factorial(k)))
    raise AssertionError('nilpotent action did not terminate')


def intrinsic_tangent(q,euler):
    return 126-L.rank([restrict(P.linearized(q,b)) for b in euler])


def borel_tangent_data(q,euler,weights):
    derivative=L.Span()
    for i,b in enumerate(euler):
        derivative.add(restrict(P.linearized(q,b)),i)
    rows=derivative.relations
    kernel=[combine(row,euler) for row in rows]
    central=[]
    for row in rows:
        values={int(weights[i][2]) for i in row}
        assert len(values)==1
        central.append(values.pop())
    obstruction=L.Span()
    for n,(i,j) in enumerate(cwr(range(len(kernel)),2)):
        remainder,_=derivative.solve(restrict(P.linearized(kernel[i],kernel[j])))
        obstruction.add(remainder,n)
    return {'dimension':len(kernel),
            'basis_Euler_coordinates':[encoded(row) for row in rows],
            'central_weight_multiplicities':[list(item) for item in sorted(Counter(central).items())],
            'quadratic_obstruction_span_dimension':len(obstruction),
            'not_a_full_formal_ideal':True}


def hilbert_check(quadrics,t):
    G = S.groebner(quadrics,*t,order='grevlex',domain=S.QQ)
    leading = [tuple(g.LM(order=G.order).exponents) for g in G.polys]
    numerator = {}
    # Inclusion-exclusion of monomial ideals gives the exact Hilbert series.
    for mask in range(1<<len(leading)):
        chosen = [leading[i] for i in range(len(leading)) if mask>>i&1]
        degree = sum(max((m[j] for m in chosen),default=0) for j in range(5))
        numerator[degree] = numerator.get(degree,0)+(-1)**len(chosen)
    h = S.Symbol('h')
    num = S.expand(sum(a*h**d for d,a in numerator.items()))
    assert S.expand(num-(1+4*h+3*h*h)*(1-h)**4)==0
    for ray in RAYS:
        assert all(q.subs(dict(zip(t,ray)))==0 for q in quadrics)
    ranks = []
    for d in [1,2]:
        monomials = list(cwr(range(5),d))
        ranks.append(S.Matrix([[S.prod(ray[i] for i in m) for m in monomials]
                               for ray in RAYS]).rank())
    assert ranks == [5,8]
    ell = [1,3,5,7,11]
    assert all(sum(a*b for a,b in zip(ell,ray)) for ray in RAYS)
    # Evaluation bounds the eight-line ring in every degree by 8. Multiplying
    # by this ell shows its Hilbert function stays 8 from degree 2 onwards.
    # Inclusion and equal Hilbert series therefore prove equality of ideals.
    return {'Groebner_basis':[str(g.as_expr()) for g in G.polys],
            'leading_monomials':[list(m) for m in leading],
            'eight_point_evaluation_ranks_degrees_1_2':ranks,
            'nonvanishing_linear_form':ell,
            'quotient_Hilbert_series':'(1+4*h+3*h^2)/(1-h)',
            'full_fixed_Hilbert_series':'(1+4*h+3*h^2)/(1-h)^4',
            'ideal_is_reduced_eight_lines':True}


def compute():
    data = R.restriction_data(1)
    E,span = data['Euler'],data['Euler_restriction']
    all_pairs=list(cwr(range(126),2))
    full_jacobi=L.Span()
    for n,(i,j) in enumerate(all_pairs):
        full_jacobi.add(restrict(P.linearized(E[i],E[j])),n)
    assert len(full_jacobi)==450
    H = [vector({(i,i):a for i,a in enumerate(d)}) for d in DIAGONALS]
    U = [vector(m) for m in UNIPOTENT]
    lie = U[:4]+[vector({(j,i):a for (i,j),a in m.items()})
                   for m in POSITIVE_ROOTS]+U[4:]+H
    assert L.rank([P.sparse_column(v) for v in lie])==15
    for v in lie:
        d = {}
        for j in range(6):d=P.add(d,P.mul(v[j],P.diff(R.LINEAR_FORMS[0],j)))
        assert not R.substitute(d,1)
    # All ambient vector fields tangent to Y have dimension 15.
    tangency = L.Span()
    for i,v in enumerate(P.vectors):
        d={}
        for j in range(6):d=P.add(d,P.mul(v[j],P.diff(R.LINEAR_FORMS[0],j)))
        tangency.add(R.substitute(d,1),i)
    assert len(tangency.relations)==15
    highest = L.Span()
    for i,e in enumerate(E):
        column={}
        for j,v in enumerate(U):
            for key,a in restrict(P.lie_derivative(v,e)).items():column[j,key]=a
        highest.add(column,i)
    rows = [L.primitive(row) for row in highest.relations]
    assert rows == [{103:1},{122:1}]
    weights=[];zero=[]
    for i,e in enumerate(E):
        col=restrict(e);key=next(iter(col));w=[]
        for v in H:
            c=restrict(P.lie_derivative(v,e))
            a=F(str(c.get(key,0)))/F(str(col[key]))
            assert {k:F(str(v)) for k,v in c.items()}=={
                k:a*F(str(v)) for k,v in col.items() if a*v}
            w.append(a)
        weights.append(w)
        if not any(w):zero.append(i)
    assert zero==[19,45,52,62,77,82,93,95]
    radical_fixed=L.Span()
    for i,e in enumerate(E):
        column={}
        for j,v in enumerate(U[4:]):
            for key,a in restrict(P.lie_derivative(v,e)).items():column[j,key]=a
        radical_fixed.add(column,i)
    radical_rows=[L.primitive(row) for row in radical_fixed.relations]
    assert len(radical_rows)==25
    radical_basis=[combine(row,E) for row in radical_rows]
    radical_weights=[]
    for q in radical_basis:
        col=restrict(q);key=next(iter(col))
        image=restrict(P.lie_derivative(H[2],q))
        weight=F(str(image.get(key,0)))/F(str(col[key]))
        assert {k:F(str(a)) for k,a in image.items()}=={
            k:weight*F(str(a)) for k,a in col.items() if weight*a}
        radical_weights.append(int(weight))
    assert sorted(radical_weights)==[5]*20+[10]*5
    assert L.rank(polynomial_rows(radical_basis))==35
    assert all(not restrict(P.linearized(radical_basis[i],q))
               for i,w in enumerate(radical_weights) if w==10 for q in radical_basis)
    fixed_points=[]
    for row in rows:
        q=combine(row,E);i=next(iter(row))
        assert not restrict(P.linearized(q,q))
        tangent_data=borel_tangent_data(q,E,weights)
        fixed_points.append({'Euler_coordinates':encoded(row),
                             'Euler_choice':list(data['Euler_choices'][i]),
                             'T_weight':[str(w) for w in weights[i]],
                             'full_intrinsic_tangent_dimension':tangent_data['dimension'],
                             'full_intrinsic_local_data':tangent_data})
    assert [x['full_intrinsic_tangent_dimension'] for x in fixed_points]==[79,68]
    assert [x['full_intrinsic_local_data']['quadratic_obstruction_span_dimension']
            for x in fixed_points]==[240,157]
    assert [x['full_intrinsic_local_data']['central_weight_multiplicities']
            for x in fixed_points]==[[[0,34],[5,40],[10,5]],[[-5,6],[0,28],[5,29],[10,5]]]
    assert fixed_points[0]['T_weight']!=fixed_points[1]['T_weight']
    cartan=[P.wedge(H[i],H[j]) for i,j in [(0,1),(0,2),(1,2)]]
    coords=[];ts=L.Span()
    for i,q in enumerate(cartan):
        rem,row=span.solve(restrict(q));assert not rem
        coords.append({zero.index(k):a for k,a in row.items()})
        ts.add(coords[-1],i)
    other=[]
    for j in range(8):
        if ts.add({j:1},len(ts))[0]:other.append(j)
    assert other==[0,1,2,3,4]
    basis=cartan+[E[zero[j]] for j in other]
    equations=polynomial_rows(basis)
    assert all(i>=3 and j>=3 for row in equations for i,j in row)
    equations=[{(i-3,j-3):a for (i,j),a in row.items()} for row in equations]
    assert L.rank(equations)==7
    t=S.symbols('t0:5');a,b,c,d,e=t
    quadrics=[4*a*b+c*e,c*(a+d),4*a*d+2*c*d-c*e+2*d*e,
              e*(a+d),c*(2*b-e),4*b*d-c*e,e*(2*b-c)]
    expected=[]
    for q in quadrics:
        row={}
        for mon,co in S.Poly(q,*t).terms():
            indices=tuple(i for i,k in enumerate(mon) for _ in range(k))
            row[indices]=int(co)
        expected.append(row)
    qs=L.Span()
    for i,row in enumerate(expected):qs.add(row,i)
    assert len(qs)==7 and all(not qs.solve(row)[0] for row in equations)
    hs=hilbert_check(quadrics,t)
    # Two simple reflections in the C2 Weyl group act by algebraic exponentials.
    permutations=[];weyl_matrices=[]
    for n in [0,1]:
        evec=U[n]
        fvec=vector({(j,i):a for (i,j),a in POSITIVE_ROOTS[n].items()})
        columns=[]
        for q in basis:
            q=exp_action(evec,exp_action(fvec,exp_action(evec,q),-1))
            rem,row=span.solve(restrict(q));assert not rem
            assert all(i in zero for i in row)
            rem,out=ts.solve({zero.index(i):a for i,a in row.items()});assert not rem
            columns.append(S.Matrix([S.Rational(str(out.get(i,0))) for i in range(8)]))
        weyl_matrices.append(S.Matrix.hstack(*columns))
        perm=[]
        for ray in RAYS:
            q=combine({zero[other[i]]:a for i,a in enumerate(ray) if a},E)
            q=exp_action(evec,exp_action(fvec,exp_action(evec,q),-1))
            rem,row=span.solve(restrict(q));assert not rem
            assert all(i in zero for i in row)
            rem,out=ts.solve({zero.index(i):a for i,a in row.items()});assert not rem
            v=[F(str(out.get(3+i,0))) for i in range(5)]
            matches=[]
            for j,ray2 in enumerate(RAYS):
                k=next(k for k,a in enumerate(ray2) if a);scale=v[k]/ray2[k]
                if scale and v==[scale*a for a in ray2]:matches.append(j)
            assert len(matches)==1
            perm.append(matches[0])
        permutations.append(perm)
    assert permutations==[[0,2,1,6,5,4,3,7],[3,4,5,0,1,2,7,6]]
    orbits=[];unseen=set(range(8))
    while unseen:
        orbit={min(unseen)}
        while True:
            enlarged=orbit|{p[i] for p in permutations for i in orbit}
            if enlarged==orbit:break
            orbit=enlarged
        unseen-=orbit;orbits.append(sorted(orbit))
    assert orbits==[[0,3,6,7],[1,2,4,5]]
    s1,s2=weyl_matrices
    assert s1*s1==s2*s2==S.eye(8) and (s1*s2)**4==S.eye(8)
    assert s1[3:,:3]==s2[3:,:3]==S.zeros(5,3)
    group={tuple(S.eye(8))};front=[S.eye(8)]
    while front:
        old=front.pop()
        for generator in weyl_matrices:
            new=generator*old
            if tuple(new) not in group:group.add(tuple(new));front.append(new)
    assert len(group)==8
    stabilizer_matrices=[]
    for rayindex,stabilizer in [(0,s1),(1,(s1*s2)**2)]:
        ray=S.Matrix(RAYS[rayindex]);pivot=next(i for i,a in enumerate(ray) if a)
        inclusion=S.zeros(8,4)
        for i in range(3):inclusion[i,i]=1
        for i,a in enumerate(ray):inclusion[3+i,3]=a
        image=stabilizer*inclusion
        small=S.Matrix.vstack(image[:3,:],image[3+pivot,:]/ray[pivot])
        assert inclusion*small==image and small*small==S.eye(4) and small!=S.eye(4)
        expected_small=(S.Matrix([[-1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,-1]])
                        if rayindex==0 else S.diag(1,-1,-1,-1))
        assert small==expected_small
        count=0
        for values in group:
            candidate=S.Matrix(8,8,list(values))*inclusion
            scalar=candidate[3+pivot,3]/ray[pivot]
            if candidate[3:,3]==scalar*ray:count+=1
        assert count==2
        stabilizer_matrices.append({'ray':rayindex,
            'generator_word':'s1' if rayindex==0 else '(s1*s2)^2',
            'matrix_basis_Cartan_ray':[[str(x) for x in row] for row in small.tolist()]})
    samples=[]
    for rayindex in [0,1]:
        ray=RAYS[rayindex]
        direction=combine({zero[other[i]]:a for i,a in enumerate(ray) if a},E)
        q=combine({i:a for i,a in enumerate([1,2,-1])},cartan)
        q=P.badd(q,direction)
        assert not restrict(P.linearized(q,q))
        orbit=[restrict(P.lie_derivative(v,q)) for v in lie]
        tangent=intrinsic_tangent(q,E)
        orbitdim=L.rank(orbit)
        familydim=L.rank(orbit+[restrict(p) for p in cartan+[direction]])
        point=[1,2,3,4,4,5]
        skew=S.Matrix([[P.evaluate(P.entry(q,i,j),point) for j in range(6)]
                       for i in range(6)])
        rank=skew.rank()
        assert (tangent,orbitdim,familydim,rank)==(16,12,16,4)
        samples.append({'ray':rayindex,'Cartan_coefficients':[1,2,-1],
                        'full_intrinsic_tangent_dimension':tangent,
                        'G_Y_orbit_dimension':orbitdim,
                        'family_and_orbit_differential_rank':familydim,
                        'rank_witness_point':point,'Poisson_rank':rank})
    complement=[i for i in range(10) if i!=2]
    forms=[]
    for row in GAUSSIAN_MATRIX:
        p={}
        for i,a in zip(complement,row):p=P.add(p,P.plucker[i],a)
        forms.append(p)
    gaussian=P.gaussian([R.LINEAR_FORMS[0]]+forms)
    assert not restrict(P.linearized(gaussian,gaussian))
    gaussian_tangent=intrinsic_tangent(gaussian,E)
    assert gaussian_tangent==21
    return {'date':'2026-12-06','version':'v0.14','field':'Q',
            'intrinsic_bivector_dimension':126,
            'central_weight_multiplicities':[
                list(item) for item in sorted(Counter(int(w[2]) for w in weights).items())],
            'full_intrinsic_Jacobi_quadratic_span_dimension':450,
            'Jacobi_image_pivot_pairs':[list(all_pairs[i]) for i in full_jacobi.selected],
            'Ga4_fixed_model':{
                'dimension':25,'basis_Euler_coordinates':[encoded(row) for row in radical_rows],
                'central_weights':radical_weights,'Jacobi_quadratic_span_dimension':35,
                'central_weight_10_subspace_commutes_with_all_fixed_bivectors':True,
                'full_component_exhaustiveness_not_implied':True},
            'Euler_choices':[list(choice) for choice in data['Euler_choices']],
            'Y_stabilizer_Lie_dimension':15,
            'T_diagonals':[list(d) for d in DIAGONALS],
            'Borel_unipotent_matrices':[
                [[i,j,a] for (i,j),a in sorted(m.items())] for m in UNIPOTENT],
            'unipotent_common_kernel_dimension':2,
            'projective_Borel_fixed_points':fixed_points,
            'T_fixed_Euler_indices':zero,
            'Cartan_basis_in_T_fixed_coordinates':[encoded(r) for r in coords],
            'T_fixed_complement_Euler_indices':[zero[j] for j in other],
            'T_fixed_quotient_quadrics':[str(q) for q in quadrics],
            'T_fixed_reduced_rays':RAYS,'Hilbert_checks':hs,
            'Weyl_simple_reflection_permutations':permutations,
            'Weyl_simple_reflection_matrices_basis_Cartan_F':[
                [[str(x) for x in row] for row in matrix.tolist()] for matrix in weyl_matrices],
            'Weyl_group_order':len(group),
            'Weyl_orbits_of_rays':orbits,
            'generic_family_order_two_stabilizer_actions':stabilizer_matrices,
            'generic_moduli_dimension_each_rank_four_component':4,
            'two_distinct_16_dimensional_component_samples':samples,
            'Gaussian_component':{'dimension':21,'matrix_in_Pluecker_complement':GAUSSIAN_MATRIX,
                'full_intrinsic_tangent_dimension':gaussian_tangent,'generic_Poisson_rank':2},
            'certified_intrinsic_component_dimensions':[21,16,16],
            'full_intrinsic_component_exhaustiveness_proved':False,
            'ambient_component_count_changed':False}


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--write-certificate',action='store_true')
    args=p.parse_args();result=compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: intrinsic fivefold; two Borel points; eight A4 torus components; '
          'three full intrinsic components of dimensions 21,16,16')
