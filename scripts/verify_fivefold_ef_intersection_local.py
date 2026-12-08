#!/usr/bin/env python3
"""Full finite local presentation at the E/F intersection point.

All 126 intrinsic Euler directions are retained. A verified two-torus
splitting removes 12 orbit directions and, by the formal implicit-function
argument, 33 negative-weight image variables. The remaining exact
81-variable quadratic presentation has embedding dimension seven.
Two- and three-jets give a genuine cubic and the local dimension upper
bound 16. An exact rational four-parameter family attains this bound.
Its smooth fixed branch and the degree-one top-dimensional initial support
give a unique smooth dimension-16 formal branch and multiplicity one.
The smaller branches and the full primary decomposition remain undetermined.
"""
from argparse import ArgumentParser
from collections import Counter
from copy import deepcopy
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_linear_family as X
import verify_mixed_pj_seventh_probe as J

C,L,P,V,F=X.C,X.C.L,X.P,X.V,flint.fmpq
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_ef_intersection_local.json'
POINT=[2,1,-1,2,1,2,4]
BASE={51:-2,53:-6,83:-4,94:2,86:-1,88:1,99:-1,119:1,101:2,104:1}
NORMALS=[
    {105:1},
    {53:1},
    {104:1,99:-1,88:1,55:F(-1,2)},
    {93:1,62:-1,77:-2,19:1,52:-2,45:-1},
    {97:1,34:F(-1,2),29:1,54:F(-3,2)},
    {65:1,20:F(-1,2),25:F(-3,2),17:F(-1,2),61:2,28:2,26:7,63:F(1,4),30:-1},
    {67:1,35:F(1,2),32:4},
]
NORMAL_WEIGHTS=[(0,-1),(0,0),(0,0),(0,1),(2,1),(2,2),(4,2)]
SECTION_PAIRS=[(0,1),(0,2),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
FOUR_FAMILY_IMAGES=[
    {10:1,41:2}, {13:1,15:1,41:1}, {14:1,47:2},
    {19:1,45:-1,52:-2,77:-2}, {21:1}, {23:1}, {27:1},
    {42:1}, {48:1}, {55:1,88:-2,99:2}, {56:1}, {91:1}, {94:1},
]
FOUR_FAMILY_IMAGE_WEIGHTS=[2,2,1,1,2,2,1,1,0,0,2,1,0]


def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(c)]
            for i,c in sorted(row.items()) if c]


def digest(data):
    return sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def weights(diagonal,scalar):
    sections=[diagonal[i]+diagonal[j] for i,j in SECTION_PAIRS]
    return [sum(sections[i] for i in inds)+scalar
            for inds in combinations(range(9),4)]


def polynomial(row,variables):
    return S.expand(sum(S.Rational(str(c))*S.prod(variables[i] for i in mon)
                        for mon,c in row.items()))


def minimal_jets(q,E,D,normals,degree_limit=3):
    terms={(i,):V.combine(n,E) for i,n in enumerate(normals)}
    residuals={};stages=[]
    for degree in range(2,degree_limit+1):
        rhs={};old=sorted(terms.items(),key=lambda v:(len(v[0]),v[0]))
        for ii,(m,left) in enumerate(old):
            for n,right in old[ii:]:
                if len(m)+len(n)!=degree:
                    continue
                mon=tuple(sorted(m+n))
                L.accumulate(rhs.setdefault(mon,{}),
                    P.sparse_column(P.linearized(left,right)),
                    F(1,2) if m==n else F(1))
        for mon,col in rhs.items():
            remainder,lift=D.solve(col)
            for key,c in remainder.items():
                residuals.setdefault(key,{})[mon]=c
            if lift:
                terms[mon]=V.combine({i:-c for i,c in lift.items()},E)
        initials=J.initial_rows(residuals)
        stages.append({'ordinary_degree':degree,
                       'corrected_tensor_parameter_monomials':len(terms),
                       'nonzero_residual_coefficient_rows':len(residuals),
                       'independent_initial_rows':len(initials),
                       'initial_rows':list(map(encode,initials))})
    return stages,residuals


def full_quadratic_model(q,E,D,normals,first_weights,export):
    selected=[i for i in D.selected if first_weights[i]>=0]
    basis=[V.combine(n,E) for n in normals]+[E[i] for i in selected]
    rows={}
    for i,b in enumerate(basis):
        for key,c in P.sparse_column(P.linearized(q,b)).items():
            rows.setdefault(key,{})[(i,)]=c
    for i,j in combinations_with_replacement(range(len(basis)),2):
        for key,c in P.sparse_column(P.linearized(basis[i],basis[j])).items():
            rows.setdefault(key,{})[(i,j)]=c*(F(1,2) if i==j else F(1))
    rows={k:r for k,r in rows.items() if r}
    ordered=sorted(rows.items());span=L.Span()
    for i,(_,r) in enumerate(ordered):
        span.add(r,i)
    selected_generators=[ordered[i][1] for i in span.selected]
    assert all(not span.solve(r)[0] for _,r in ordered)
    assert len(selected)==74 and len(basis)==81
    assert len(ordered)==954 and len(selected_generators)==303
    linear=L.Span()
    for i,r in enumerate(selected_generators):
        linear.add({m:c for m,c in r.items() if len(m)==1},i)
    assert len(linear)==74
    if export:
        names=['x'+str(i) for i in range(7)]+['y'+str(i) for i in range(74)]
        def expression(row):
            return '+'.join('('+str(c)+')*'+'*'.join(names[j] for j in m)
                            for m,c in sorted(row.items()))
        source='// Full E/F intersection germ: 12 smooth orbit variables omitted.\n'
        source+='// Exact 81-variable presentation; no formal primary decomposition claimed.\n'
        source+='ring r=0,('+','.join(names)+'),ds;\n'
        source+='ideal I='+',\n'.join(map(expression,selected_generators))+';\n'
        source+='// Optional additional computation: ideal J=std(I); dim(J);\n'
        path=Path(export);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(source)
    return {
        'normal_variable_count':7,'remaining_image_variable_count':74,
        'remaining_image_Euler_indices':selected,
        'negative_image_Euler_indices':[i for i in D.selected if first_weights[i]<0],
        'negative_image_count':33,'finite_presentation_variable_count':81,
        'all_nonzero_Jacobi_coefficient_rows':len(ordered),
        'independent_quadratic_generator_count':len(span),
        'selected_Jacobi_coefficient_row_positions':span.selected,
        'independent_generators_sha256':digest(list(map(encode,selected_generators))),
        'all_coefficient_rows_sha256':digest([
            [[key[0],list(key[1])],encode(r)] for key,r in ordered]),
        'coefficient_monomial_count':sum(len(r) for _,r in ordered),
        'linear_equation_rank':len(linear),
        'all_equations_have_ordinary_degree_at_most_two':True,
        'full_completion_uses_weighted_formal_inverse_function_proof':True,
    }


def closed_family(qrow,E,lie,coordinates,normals):
    a,c,d=S.symbols('a c d')
    correction={55:F(1,4),88:F(-1,2),99:F(1,2)}
    family={i:S.Rational(str(v)) for i,v in qrow.items()}
    for scalar,r in [(a,normals[0]),(c,normals[2]),(d,normals[3]),(a*d,correction)]:
        L.accumulate(family,r,scalar)
    fq=V.combine(family,E)
    assert all(S.expand(v)==0 for v in P.sparse_column(P.linearized(fq,fq)).values())
    def value(rr):
        return {i:F(str(S.sympify(v).subs({a:1,c:1,d:1}))) for i,v in rr.items()
                if S.sympify(v).subs({a:1,c:1,d:1})}
    sample=value(family);sq=V.combine(sample,E)
    jacobian=[P.sparse_column(P.linearized(sq,e)) for e in E]
    orbit=[P.sparse_column(P.lie_derivative(v,sq)) for v in lie]
    D,wD=X.G.rank_witness(jacobian)
    GG,wG=X.G.rank_witness(orbit)
    HH,wH=X.G.rank_witness(orbit+[P.sparse_column(sq)])
    tangent=[P.sparse_column(V.combine(value({i:S.diff(v,t) for i,v in family.items()}),E))
             for t in (a,c,d)]
    total,wTotal=X.G.rank_witness(orbit+[P.sparse_column(sq)]+tangent)
    assert [126-len(D),len(GG),len(HH),len(total)]==[16,12,13,15]
    return {
        'parameter_order':['a','c','d'],
        'formula':'q+a*N0+c*N2+d*N3+a*d*K',
        'K_Euler_coordinates':encode(correction),
        'all_Euler_coefficients':[[i,str(S.factor(v))] for i,v in sorted(family.items())],
        'all_parameter_Jacobi_identity':True,
        'rational_witness':['1','1','1'],
        'witness_full_tangent_G_H_and_family_dimensions':[16,12,13,15],
        'witness_full_Jacobi_rank':wD,'witness_G_orbit_rank':wG,
        'witness_H_orbit_rank':wH,'witness_H_and_family_rank':wTotal,
        'witness_does_not_by_itself_prove_local_dimension_sixteen':True,
    }


def integrated_four_family(qrow,E,lie,D,normals):
    """A whole rational family, verified in all intrinsic Euler directions.

    The denominator is a unit at the origin. The correction vectors belong
    to the already selected image complement, so the normal coordinates
    are exactly (a,b,c,d,0,0,0), with db/dw=4 at the origin.
    No finite-jet extrapolation enters this construction.
    """
    a,c,d,w=S.symbols('a c d w')
    parameters=(a,c,d,w)
    delta=(c+1)*w+2
    h=a*d/(2*delta)
    r=w*d/delta
    b=w*(3*c+4-6*h)
    coefficients=[
        (c-2*h)*r*r/2, r*r, 2*r, (2*h-3*c-4)*r/2,
        -2*w*h*r*r, (c+1-2*h)*r*r, -2*(1+w*h)*r,
        (b-6)*r, S.Integer(0), h, -(c+1)*r*r, 2*r, 2*w*h,
    ]
    family={i:S.Rational(str(v)) for i,v in qrow.items()}
    for scalar,n in zip((a,b,c,d),normals[:4]):
        L.accumulate(family,n,scalar)
    for scalar,n in zip(coefficients,FOUR_FAMILY_IMAGES):
        L.accumulate(family,n,scalar)
    family={i:S.factor(v) for i,v in family.items() if S.cancel(v)!=0}
    gw=weights([1,-1,-1,-1,1],2)
    hw=weights([1,0,0,-1,0],1)
    assert all(i in D.selected for n in FOUR_FAMILY_IMAGES for i in n)
    for n,weight in zip(FOUR_FAMILY_IMAGES,FOUR_FAMILY_IMAGE_WEIGHTS):
        assert all(gw[i]==0 and hw[i]==weight for i in n)

    # Multiply by a parameter scalar only: its Schouten differential is zero.
    # The resulting tensor is polynomial over Q[a,c,d,w], and every chart
    # coefficient of its full Jacobi tensor is checked in that exact ring.
    context=flint.fmpq_mpoly_ctx.get(['a','c','d','w'])
    numerator={}
    for i,value in family.items():
        poly=S.Poly(S.cancel(2*delta**3*value),*parameters)
        numerator[i]=context.from_dict({m:F(str(v)) for m,v in poly.terms()})
    assert not any(P.linearized(V.combine(numerator,E),V.combine(numerator,E)))
    origin=dict.fromkeys(parameters,S.Integer(0))
    origin_row={i:F(str(v.subs(origin))) for i,v in family.items() if v.subs(origin)}
    assert origin_row==qrow
    origin_derivatives=[]
    for par,j,scale in [(a,0,1),(c,2,1),(d,3,1),(w,1,4)]:
        row={i:F(str(S.diff(v,par).subs(origin))) for i,v in family.items()
             if S.diff(v,par).subs(origin)}
        assert row=={i:F(v)*scale for i,v in normals[j].items()}
        origin_derivatives.append(row)
    q=V.combine(qrow,E)
    origin_orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in lie]
    _,origin_rank= X.G.rank_witness(origin_orbit+[P.sparse_column(q)]+
        [P.sparse_column(V.combine(n,E)) for n in origin_derivatives])
    assert origin_rank['rank']==16
    # The earlier three-parameter family is the exact w=0 restriction.
    old={i:S.Rational(str(v)) for i,v in qrow.items()}
    for scalar,n in [(a,normals[0]),(c,normals[2]),(d,normals[3]),
                     (a*d,{55:F(1,4),88:F(-1,2),99:F(1,2)})]:
        L.accumulate(old,n,scalar)
    assert all(S.cancel(family.get(i,0).subs(w,0)-old.get(i,0))==0
               for i in set(family)|set(old))

    sample_point=dict.fromkeys(parameters,S.Integer(1))
    sample={i:F(str(v.subs(sample_point))) for i,v in family.items() if v.subs(sample_point)}
    sq=V.combine(sample,E)
    jd,jd_cert=X.G.rank_witness([P.sparse_column(P.linearized(sq,e)) for e in E])
    orbit=[P.sparse_column(P.lie_derivative(v,sq)) for v in lie]
    gg,gg_cert=X.G.rank_witness(orbit)
    hh,hh_cert=X.G.rank_witness(orbit+[P.sparse_column(sq)])
    derivatives=[]
    for par in parameters:
        row={i:F(str(S.diff(v,par).subs(sample_point))) for i,v in family.items()
             if S.diff(v,par).subs(sample_point)}
        derivatives.append(P.sparse_column(V.combine(row,E)))
    total,total_cert=X.G.rank_witness(orbit+[P.sparse_column(sq)]+derivatives)
    assert [126-len(jd),len(gg),len(hh),len(total)]==[16,12,13,16]
    matrices=V.POSITIVE_ROOTS+[
        {(j,i):value for (i,j),value in n.items()} for n in V.POSITIVE_ROOTS]
    matrices += [{(2,j):1} for j in [0,1,3,4]]
    matrices += [{(i,i):value for i,value in enumerate(row)} for row in V.DIAGONALS]
    stabilizers=[]
    for relation in gg.relations:
        matrix=S.zeros(5)
        for i,coefficient in relation.items():
            for ij,value in matrices[i].items():
                matrix[ij]+=S.Rational(str(coefficient))*value
        stabilizers.append(matrix)
    assert len(stabilizers)==3
    assert all(left*right==right*left for left,right in combinations(stabilizers,2))
    semisimple=stabilizers[0]+stabilizers[1]+3*stabilizers[2]
    eigenvalues=[S.Rational(-12),S.Rational(81,4),S.Rational(73,4),
                 S.Rational(-49,4),S.Rational(-57,4)]
    lam=S.Symbol('lambda')
    assert S.expand(semisimple.charpoly(lam).as_expr()-S.prod(lam-v for v in eigenvalues))==0
    assert len(set(eigenvalues))==5
    return {
        'parameter_order':list(map(str,parameters)),
        'domain':'D((c+1)*w+2) in A4',
        'delta':str(delta),'h':str(h),'r':str(r),'normal_b':str(b),
        'image_basis_Euler_coordinates':list(map(encode,FOUR_FAMILY_IMAGES)),
        'image_basis_second_weights':FOUR_FAMILY_IMAGE_WEIGHTS,
        'image_coefficients':list(map(lambda v:str(S.factor(v)),coefficients)),
        'all_Euler_coefficients':[[i,str(v)] for i,v in sorted(family.items())],
        'denominator_clearing_scalar':str(2*delta**3),
        'cleared_numerator_parameter_monomials':sum(len(v) for v in numerator.values()),
        'all_126_direction_Jacobi_identity_over_Q_a_c_d_w':True,
        'origin_Euler_coefficients':encode(origin_row),
        'origin_normal_derivatives':list(map(encode,origin_derivatives)),
        'origin_H_and_family_rank':origin_rank,
        'all_corrections_in_selected_Jacobi_image_complement':True,
        'first_torus_fixes_entire_family':True,
        'normal_coordinate_map_etale_at_origin_determinant_up_to_sign':4,
        'old_three_parameter_family_is_w_zero':True,
        'fixed_minimal_formal_branch_dimension':4,
        'sample_parameter_values':['1','1','1','1'],
        'sample_Euler_coefficients':encode(sample),
        'sample_tangent_G_H_family_dimensions':[16,12,13,16],
        'sample_full_Jacobi_rank':jd_cert,'sample_G_orbit_rank':gg_cert,
        'sample_H_orbit_rank':hh_cert,'sample_H_and_family_rank':total_cert,
        'sample_G_stabilizer_Lie_relations':list(map(encode,gg.relations)),
        'sample_G_stabilizer_matrices':list(map(X.matrix_encode,stabilizers)),
        'sample_G_stabilizer_is_abelian':True,
        'sample_stabilizer_regular_semisimple_combination':[1,1,3],
        'sample_stabilizer_combination_distinct_eigenvalues':list(map(str,eigenvalues)),
        'sample_G_H_stabilizer_identity_components':'Gm^3',
        'global_component_dimension':16,
        'global_component_identification_in_separate_verifier':
            'Z1; verify_fivefold_ef_component.py checks the full Euler transporter',
    }


def compute(export=None):
    E,_,_,lie=C.C.chart_model()
    euler=L.Span()
    for i,e in enumerate(E):
        euler.add(P.sparse_column(e),i)
    def ec(p):
        remainder,row=euler.solve(P.sparse_column(p));assert not remainder;return row

    # Reconstruct the original point from the entire positive model.
    EE,ww,bb,D0,N1,N2=C.local_basis()
    assert EE==E
    source,_=X.O.reconstruct_with_derivative(
        X.G.positive_values(POINT),[F(0)]*25,E,ww,bb[0],D0,N1,N2)
    source_row=ec(source)
    Q=S.Matrix([[1,0,0,0,0],[0,1,0,0,-S.Rational(1,4)],
                [0,0,1,0,0],[2,0,0,1,0],[0,2,0,0,S.Rational(1,2)]])
    g=S.Matrix([[1,1,0,0,0],[1,-1,0,0,0],[0,0,1,0,0],
                [0,0,0,S.Rational(1,2),S.Rational(1,2)],
                [0,0,0,S.Rational(1,2),-S.Rational(1,2)]])
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    for change in (Q,g):
        assert change.T*omega*change==omega and change.det()==1
    transformed=X.A.pullback(Q*g,{i:S.Rational(str(v)) for i,v in source_row.items()},S.Integer(1))
    row={i:F(str(v)) for i,v in transformed.items()}
    assert row=={i:F(v) for i,v in BASE.items()}
    q=V.combine(row,E);assert not any(P.linearized(q,q))
    jacobian=[P.sparse_column(P.linearized(q,e)) for e in E]
    D,jac_certificate=X.G.rank_witness(jacobian)
    orows=[ec(P.lie_derivative(v,q)) for v in lie]
    orb,orb_certificate=X.G.rank_witness(orows)
    orb_certificate=deepcopy(orb_certificate)
    Gdim=len(orb)
    orb.add(row,15)
    assert (126-len(D),Gdim,len(orb))==(19,12,12)
    gw=weights([1,-1,-1,-1,1],2)
    hw=weights([1,0,0,-1,0],1)
    # First torus lies in G; the second includes scalar weight one.
    fields=[
        [P.add(P.add(a,b,-1),c,F(1,5)) for a,b,c in zip(lie[12],lie[13],lie[14])],
        lie[12]]
    for field,scalar,ws in zip(fields,(0,1),(gw,hw)):
        for i,e in enumerate(E):
            assert ec(P.badd(P.lie_derivative(field,e),e,scalar))==(
                {i:F(ws[i])} if ws[i] else {})
        assert all(ws[i]==0 for i in row)
    normals=[{i:F(c) for i,c in n.items()} for n in NORMALS]
    full=L.Span()
    for i,r in enumerate(orows+[row]):
        full.add(r,i)
    for j,n in enumerate(normals):
        assert all((gw[i],hw[i])==NORMAL_WEIGHTS[j] for i in n)
        assert not any(P.linearized(q,V.combine(n,E)))
        assert full.add(n,16+j)[0]
    assert len(full)==19
    for i in D.selected:
        assert full.add({i:F(1)},23+i)[0]
    assert len(full)==126

    stages,residuals=minimal_jets(q,E,D,normals)
    x=S.symbols('x0:7')
    quadrics=[x[0]*x[5]+2*x[2]*x[4],x[2]*x[5],x[2]*x[6],
              x[3]*x[5],x[3]*x[6],x[4]*x[5],x[4]*x[6],x[5]**2,x[5]*x[6]]
    cubic=x[3]**2*x[4]
    def decoded(stage):
        return [{tuple(m):F(v) for m,v in rr} for rr in stage['initial_rows']]
    quad_actual=[polynomial(rr,x) for rr in decoded(stages[0])]
    initial_actual=[polynomial(rr,x) for rr in decoded(stages[1])]
    gb2=S.groebner(quadrics,*x,order='grevlex')
    gb3=S.groebner(quadrics+[cubic],*x,order='grevlex')
    assert S.groebner(quad_actual,*x,order='grevlex').polys==gb2.polys
    assert S.groebner(initial_actual,*x,order='grevlex').polys==gb3.polys
    assert gb2.reduce(cubic)[1]!=0
    radical=[x[5],x[2]*x[4],x[3]*x[4],x[2]*x[6],x[3]*x[6],x[4]*x[6]]
    witnesses=[]
    for r in radical:
        power=next(k for k in (1,2,3,4) if gb3.reduce(S.expand(r**k))[1]==0)
        witnesses.append([str(r),power])
    assert all(S.groebner(radical,*x,order='grevlex').reduce(f)[1]==0 for f in quadrics+[cubic])
    primes=[[4,5,6],[2,3,5,6],[2,3,4,5]]
    # Squarefree monomial ideal intersection, checked by lcm and divisibility.
    mons={tuple(int(j==i) for j in range(7)) for i in primes[0]}
    for prime in primes[1:]:
        nxt={tuple(max(a,int(j==i)) for j,a in enumerate(m)) for m in mons for i in prime}
        mons={m for m in nxt if not any(n!=m and all(a<=b for a,b in zip(n,m)) for n in nxt)}
    assert mons=={S.Poly(f,*x).monoms()[0] for f in radical}
    top_plane_witnesses=[x[2]**2*x[4],x[2]*x[5],x[2]*x[6]]
    assert all(gb3.reduce(f)[1]==0 for f in top_plane_witnesses)
    print('verified full tangent and two-torus splitting, quadratic and cubic initial equations',flush=True)
    model=full_quadratic_model(q,E,D,normals,gw,export)
    print('verified exact finite model:',model['finite_presentation_variable_count'],
          'variables,',model['independent_quadratic_generator_count'],'quadrics',flush=True)
    family=closed_family(row,E,lie,euler,normals)
    four_family=integrated_four_family(row,E,lie,D,normals)
    print('verified rational four-parameter family: full local dimension 16, smooth top branch',flush=True)
    sources=['verify_fivefold_ef_intersection_local.py','verify_fivefold_ef_linear_family.py',
             'verify_fivefold_lv_orbit_boundary.py','verify_fivefold_cubic_obstructions.py',
             'verify_fivefold_constant_strata.py','polyvectors.py',
             'verify_mixed_pj_seventh_local.py','verify_mixed_pj_seventh_probe.py']
    return {
        'date':'2026-12-08','version':'v0.42','field':'Q',
        'original_t_s_j_z_ell_n_k':POINT,
        'original_full_Euler_coefficients':encode(source_row),
        'symplectic_linearization_matrix':X.matrix_encode(Q),
        'symplectic_torus_diagonalization_matrix':X.matrix_encode(g),
        'final_base_Euler_coefficients':encode(row),
        'full_tangent_dimension':19,'G_H_orbit_dimensions':[12,12],
        'full_Jacobi_rank_certificate':jac_certificate,
        'G_orbit_rank_certificate':orb_certificate,
        'first_torus_diagonal_exponents':[1,-1,-1,-1,1],
        'first_torus_Euler_determinant_character_correction':2,
        'second_torus_diagonal_exponents':[1,0,0,-1,0],
        'second_torus_H_scalar_exponent':1,
        'all_126_joint_weight_action_identities':True,
        'normal_basis_Euler_coordinates':list(map(encode,normals)),
        'normal_joint_weights':list(map(list,NORMAL_WEIGHTS)),
        'full_orbit_normal_image_direct_sum_dimension':126,
        'full_107_image_Euler_indices':D.selected,
        'full_Euler_first_weight_multiplicities':list(map(list,sorted(Counter(gw).items()))),
        'full_image_first_weight_multiplicities':list(map(list,sorted(Counter(gw[i] for i in D.selected).items()))),
        'exact_full_finite_presentation':model,
        'minimal_formal_model_embedding_dimension':7,
        'jet_stages':stages,
        'quadratic_initial_ideal_generators':list(map(str,quadrics)),
        'additional_genuine_cubic_initial_generator':str(cubic),
        'cubic_nonzero_remainder_mod_quadratic_ideal':str(gb2.reduce(cubic)[1]),
        'computed_initial_subideal_Groebner_basis':list(map(str,gb3)),
        'radical_generators':list(map(str,radical)),
        'radical_power_membership_witnesses':witnesses,
        'radical_coordinate_prime_variable_indices':primes,
        'radical_linear_space_dimensions':[4,3,3],
        'full_local_dimension_bounds':[16,16],
        'known_distinct_E_F_global_components_through_point':True,
        'lower_bound_uses_integrated_four_family_and_twelve_orbit_directions':True,
        'closed_three_parameter_family':family,
        'integrated_four_parameter_family':four_family,
        'full_local_Hilbert_Samuel_multiplicity':1,
        'unique_top_dimensional_formal_branch_dimension':16,
        'unique_top_dimensional_formal_branch_is_regular':True,
        'multiplicity_uses_initial_ideal_sandwich_and_generic_reduced_top_plane':True,
        'top_plane_localization_unit_variable':'x2',
        'top_plane_localization_membership_witnesses':list(map(str,top_plane_witnesses)),
        'full_initial_ideal_not_asserted':True,
        'full_formal_branches_and_primary_structure_undetermined':True,
        'source_sha256':{name:sha256((ROOT/'scripts'/name).read_bytes()).hexdigest() for name in sources},
    }


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--export',help='write exact 81-variable ideal to a scratch Singular file')
    args=parser.parse_args()
    result=compute(args.export)
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: E/F intersection full germ, exact dimension 16, rational four-family, unique smooth top branch.')
