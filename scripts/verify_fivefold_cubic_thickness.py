#!/usr/bin/env python3
"""A full fifteen-dimensional fivefold Poisson component of multiplicity three.

All 126 Euler directions are used.  The exact Q(lambda) two-jet and a nonzero
cubic obstruction give the entire completed local ring via the relative
formal inverse-function argument in the manuscript.  No finite-field or
external CAS calculation is used.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import verify_fivefold_kernel_boundary as B

R, L, P, V, F = B.R, B.L, B.P, B.V, B.F
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_cubic_thickness.json'
ETA = {19: 1, 29: -32, 45: -1, 52: -2, 62: -1, 77: -2, 93: 1}
FOURS = list(combinations(range(9), 4))
SECTION_PAIRS = [(0,1),(0,2),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]


def family(a):
    return {55: -S.Rational(1,2), 86: S.Rational(1,2), 88: -1/(4*a),
            99: -S.Rational(1,2), 103: S.Integer(8), 119: a}


def exact_zero(q):
    return all(S.cancel(c) == 0 for c in P.sparse_column(q).values())


def compute():
    E, _, _, lie = R.W.C.chart_model()
    span = L.Span()
    for i,e in enumerate(E): span.add(P.sparse_column(e),i)
    def ec(q):
        remainder,row = span.solve(P.sparse_column(q))
        assert not remainder
        return row
    def local(a):
        row = {i:F(str(c)) for i,c in family(S.Rational(str(a))).items()}
        q = V.combine(row,E)
        assert not any(P.linearized(q,q))
        derivative,orbit = L.Span(),L.Span()
        for i,e in enumerate(E): derivative.add(P.sparse_column(P.linearized(q,e)),i)
        orbit_rows=[]
        for i,v in enumerate(lie):
            r=ec(P.lie_derivative(v,q));orbit_rows.append(r);orbit.add(r,i)
        G_rank=len(orbit);G_relations=list(orbit.relations)
        orbit.add(row,15)
        return row,q,derivative,orbit,orbit_rows,G_rank,G_relations

    a=S.symbols('lambda')
    q=V.combine(family(a),E)
    eta=V.combine(ETA,E)
    correction=2048*a/(2*a-1)**2
    assert exact_zero(P.linearized(q,q))
    assert exact_zero(P.linearized(q,eta))
    assert exact_zero(P.badd(P.linearized(eta,eta),P.linearized(q,E[26]),2*correction))
    assert not any(P.linearized(E[26],E[26]))
    cubic=P.sparse_column(P.linearized(eta,E[26]))
    assert len(cubic)==4
    assert set(cubic.values())=={F(-8),F(8)}
    # Thus 1/2[F,F] = correction(lambda)*t^3*[eta,E26] exactly.

    row,q2,D,orbit,orows,G_rank,G_rel=local(2)
    assert (len(D),G_rank,len(orbit))==(110,14,14)
    H_rel=list(orbit.relations)
    tangent_lambda={88:F(1,16),119:F(1)}
    assert orbit.add(tangent_lambda,16)[0]
    family_rank=len(orbit)
    assert orbit.add({i:F(c) for i,c in ETA.items()},17)[0]
    assert len(orbit)==16 and family_rank==15
    full=L.Span()
    for r in orows+[tangent_lambda,{i:F(c) for i,c in ETA.items()}]:full.add(r,len(full))
    for i in D.selected:assert full.add({i:F(1)},len(full))[0]
    assert len(full)==126
    obstruction={key:value*F(4096,9) for key,value in cubic.items()}
    remainder,lift=D.solve(obstruction)
    assert remainder==obstruction and not lift
    assert set(remainder.values())=={F(-32768,9),F(32768,9)}
    # Two actual commuting torus actions; first is a G stabilizer,
    # second combined with scalar multiplication is an H stabilizer.
    assert exact_zero(P.lie_derivative([P.add(v,u,-1) for u,v in zip(lie[12],lie[13])],q))
    assert exact_zero(P.badd(P.lie_derivative(lie[12],q),q))
    rank_matrix=S.zeros(5)
    point=[1,1,1,1,1,0]
    for (i,j),polynomial in zip(P.pairs,q2):
        if j<5:
            value=sum(S.Rational(str(c))*S.prod(S.Integer(x)**k for x,k in zip(point,m)) for m,c in polynomial.items())
            rank_matrix[i,j]=value;rank_matrix[j,i]=-value
    assert rank_matrix.rank()==4

    # Explicit Sp4 conjugation from the earlier rho curve at t=1.
    g=S.Matrix([[1,0,0,0,-S.Rational(1,2)],
                [0,1,0,-S.Rational(1,2),0],[-2,2,1,1,-1],
                [0,S.Rational(1,2),0,S.Rational(3,4),0],
                [S.Rational(1,2),0,0,0,S.Rational(3,4)]])
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert g.T*omega*g==omega and g.det()==1
    pluecker=list(combinations(range(5),2))
    coords=[{0:1},{1:1},{5:-1},{2:1},{3:1},{4:1},{5:1},{6:1},{7:1},{8:1}]
    section_action=S.zeros(9)
    for i,ij in enumerate(SECTION_PAIRS):
        for k,kl in enumerate(pluecker):
            c=g.extract(ij,kl).det()
            for j,v in coords[k].items():section_action[i,j]+=v*c
    source=json.loads((ROOT/'certificates/fivefold_radical_direction.json').read_text())
    rho={}
    for terms in source['polynomial_Poisson_curve_Euler_coefficients']:
        L.accumulate(rho,{int(i):F(c) for i,c in terms},1)
    transformed={}
    for j,J in enumerate(FOURS):
        value=sum(S.Rational(str(c))*section_action.extract(FOURS[i],J).det() for i,c in rho.items())
        if value:transformed[j]=F(str(value))
    rhorow,rhoq,rhoD,rhoorbit,rhoorows,rhoG,rhoGrel=local(F(1,2))
    assert transformed==rhorow
    assert (126-len(rhoD),rhoG,len(rhoorbit))==(28,12,12)

    # The three-dimensional G stabilizer at rho is semisimple: its Killing
    # form is nondegenerate.  This identifies it with sl2 over C.
    elementary=V.POSITIVE_ROOTS+[{(j,i):c for (i,j),c in m.items()} for m in V.POSITIVE_ROOTS]
    elementary += [{(2,j):1} for j in [0,1,3,4]]
    elementary += [{(i,i):c for i,c in enumerate(d)} for d in V.DIAGONALS]
    matrices=[]
    for rel in rhoGrel:
        m=S.zeros(5)
        for i,c in rel.items():
            for (j,k),v in elementary[i].items():m[j,k]+=S.Rational(str(c))*v
        matrices.append(m)
    assert len(matrices)==3
    matrix_basis=S.Matrix.hstack(*[S.Matrix(list(m)) for m in matrices])
    adjoints=[]
    for m in matrices:
        columns=[matrix_basis.gauss_jordan_solve(S.Matrix(list(m*n-n*m)))[0] for n in matrices]
        adjoints.append(S.Matrix.hstack(*columns))
    killing=S.Matrix([[S.trace(x*y) for y in adjoints] for x in adjoints])
    assert killing.det()!=0
    central_matrix=S.diag(1,1,0,-1,-1)
    assert all(central_matrix*m==m*central_matrix for m in matrices)

    # Joint central and SL2 Cartan weights in the actual Euler basis.
    def euler_weights(diagonal,scalar):
        section=[diagonal[i]+diagonal[j] for i,j in SECTION_PAIRS]
        return [sum(section[i] for i in inds)+scalar for inds in FOURS]
    central=euler_weights([1,1,0,-1,-1],2)
    cartan=euler_weights([-1,1,0,1,-1],0)
    assert Counter(central)=={-2:3,-1:8,0:17,1:22,2:26,3:22,4:17,5:8,6:3}
    joint=sorted(set(zip(central,cartan)))
    def project(r,weight):return {i:c for i,c in r.items() if (central[i],cartan[i])==weight}
    quotient=L.Span()
    for w in joint:
        for r in rhoorows+[rhorow]:quotient.add(project(r,w),len(quotient))
    normal_counts={}
    for w in joint:
        for r in rhoD.relations:
            if quotient.add(project(r,w),len(quotient))[0]:normal_counts[w]=normal_counts.get(w,0)+1
    expected={(0,-2):1,(0,0):1,(0,2):1,(1,-3):1,(1,-1):1,(1,1):1,(1,3):1,
              (2,-2):2,(2,0):2,(2,2):2,(3,-1):1,(3,1):1,(4,0):1}
    assert normal_counts==expected
    # The central fixed linear space has dimension17 and full quadratic ideal rank18.
    zero_ids=[i for i,w in enumerate(central) if w==0]
    fixed_quadric_rows={}
    for i in range(17):
        for j in range(i,17):
            for k,c in P.sparse_column(P.linearized(E[zero_ids[i]],E[zero_ids[j]])).items():
                fixed_quadric_rows.setdefault(k,{})[i,j]=c*(F(1,2) if i==j else 1)
    assert L.rank(list(fixed_quadric_rows.values()))==18
    fixed_tangent=17-L.rank([P.sparse_column(P.linearized(rhoq,E[i])) for i in zero_ids])
    assert fixed_tangent==5
    # A three-parameter exact family and its SL2 saturation give dimension >=5.
    u,v,w=S.symbols('u v w')
    larger={55:u,86:-u,88:-u*u/w,99:u,103:v,119:w}
    assert exact_zero(P.linearized(V.combine(larger,E),V.combine(larger,E)))
    fields=[]
    for rel in rhoGrel:
        field=[{} for _ in range(6)]
        for i,c in rel.items():field=[P.add(x,y,c) for x,y in zip(field,lie[i])]
        fields.append(field)
    saturation=[P.sparse_column(P.lie_derivative(field,q2)) for field in fields]
    for r in [{55:F(1),86:F(-1),88:F(1,2),99:F(1)},{103:F(1)},tangent_lambda]:
        saturation.append(P.sparse_column(V.combine(r,E)))
    assert L.rank(saturation)==5
    return {'version':'v0.26','date':'2026-12-07','field':'Q(lambda)',
            'family_Euler_coordinates':[[i,str(c)] for i,c in sorted(family(a).items())],
            'eta_Euler_coordinates':B.encode({i:F(c) for i,c in ETA.items()}),
            'second_correction_Euler_index':26,'second_correction_coefficient':str(S.factor(correction)),
            'full_family_Jacobi_and_two_jet_identities':True,
            'exact_Jacobi_half_bracket_is_t_cubed_times_correction_times_eta_E26':True,
            'cubic_coefficient_rows':[[[i,list(m)],str(c)] for (i,m),c in sorted(cubic.items())],
            'base_lambda':'2','full_image_rank':len(D),'full_tangent_dimension':16,
            'G_orbit_dimension':G_rank,'H_orbit_dimension':14,'family_plus_orbit_rank':family_rank,
            'G_stabilizer_Lie_relations':[B.encode(r) for r in G_rel],
            'H_stabilizer_Lie_relations':[B.encode(r) for r in H_rel],
            'full_ambient_complement_rank':126,'cubic_obstruction_mod_image_nonzero':True,
            'cubic_obstruction_coefficients_at_base':['-32768/9','32768/9'],
            'completion_uses_relative_formal_inverse_function_proof':'C[[u1,...,u14,z,t]]/(t^3)',
            'unique_full_component_dimension':15,'generic_multiplicity':3,
            'generic_G_stabilizer_identity_component':'Gm','generic_H_stabilizer_identity_component':'Gm^2',
            'full_finite_extensions_not_classified':True,
            'Poisson_rank_witness_point':point[:5],'Poisson_rank':4,
            'rho_conjugating_matrix':[[str(x) for x in g.row(i)] for i in range(5)],
            'rho_conjugation_verified_on_all_126_Euler_coefficients':True,
            'rho_parameter':'1/2','rho_full_tangent_dimension':28,'rho_G_H_orbit_dimensions':[12,12],
            'rho_G_stabilizer_Killing_determinant':str(killing.det()),
            'rho_joint_normal_weights':[[list(w),n] for w,n in sorted(normal_counts.items())],
            'rho_central_fixed_Euler_indices':zero_ids,'rho_central_fixed_quadratic_rank':18,
            'rho_central_fixed_tangent_dimension':fixed_tangent,
            'rho_central_fixed_actual_family_saturation_dimension':5,
            'rho_full_local_ring_not_determined':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: unique fivefold component dim15, full completion C[[15,t]]/(t^3), rho normal representation and smooth fixed germ.')
