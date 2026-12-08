#!/usr/bin/env python3
"""The entire positive F-resonance germ and its third, torus-type branch.

An actual polynomial Poisson curve integrates the third simple tangent.
Together with the F line and the actual square-zero ribbon supplied by the
F+ curve and its extra kernel, it identifies the ENTIRE three-normal ideal
as (U*V,W*(U+V)).  The manuscript gives the coordinate and Nakayama argument;
no finite-jet stabilization is used.  All Jacobi directions are intrinsic.
"""
from argparse import ArgumentParser
from copy import deepcopy
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_f_plus_local as FP
import verify_fivefold_constant_core as K
import verify_fivefold_rho_leaves as R

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_f_positive_resonance.json'
P,V,L,F=G.P,G.V,G.L,G.Q

# Five-dimensional basis order is (e1,e2,e3,e4,e5), with radical e3.
CONJUGATING_MATRIX=S.Matrix([
    [-1,-1,0,S.Rational(1,2),-S.Rational(1,2)],
    [-1,-1,0,-S.Rational(1,2),S.Rational(1,2)],
    [0,0,1,-S.Rational(1,4),S.Rational(1,2)],
    [0,1,0,0,-S.Rational(1,2)],
    [1,0,0,-S.Rational(1,2),0]])
R1={11:4,19:-1,21:-2,45:-2,52:1,62:1,77:1,82:-1,95:-1}
R2={45:-2,52:-2,82:-2,93:1}
TORUS_FIXED=[11,19,21,45,52,62,77,82,90,93,95]


def degeneration_weights():
    pairs=G.A.C.SECTION_PAIRS
    return [3-sum(int(i in (3,4))+int(j in (3,4))
                  for i,j in (pairs[k] for k in four))
            for four in G.A.C.FOURS]


@lru_cache(maxsize=1)
def transformed_directions():
    return tuple(G.A.pullback(CONJUGATING_MATRIX.inv(),
        {i:S.Integer(v) for i,v in row.items()},S.Integer(1)) for row in (R1,R2))


def curve(t):
    """Polynomial family, reconstructed without a stored coefficient table."""
    t=S.sympify(t);weights=degeneration_weights();out={}
    for d,row in enumerate(transformed_directions(),1):
        for i,c in row.items():
            # Cancellation occurs before specializing t=0.
            out.setdefault(i,{})[d+weights[i]]=c
    result={}
    for i,terms in out.items():
        assert all(k>=0 or c==0 for k,c in terms.items())
        value=S.factor(sum(c*t**k for k,c in terms.items()))
        if value!=0:result[i]=value
    return result


def encode_monomials(row):
    return [[list(m),str(c)] for m,c in sorted(row.items())]


def polynomial_tensor(row,t,E):
    ctx=flint.fmpq_mpoly_ctx.get(('t',))
    values={i:ctx.from_dict({m:F(str(c)) for m,c in
        S.Poly(S.cancel(v),t,domain=S.QQ).terms()}) for i,v in row.items()}
    return V.combine(values,E)


def intersection(left,right,variables):
    z=S.Dummy('z')
    gb=S.groebner([z*f for f in left]+[(1-z)*f for f in right],
                   z,*variables,order='lex',domain=S.QQ)
    return [p.as_expr() for p in gb.polys if not p.as_expr().has(z)]


def compute():
    E,_,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        rem,row=coordinates.solve(P.sparse_column(tensor));assert not rem;return row
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    M=CONJUGATING_MATRIX
    assert M.T*omega*M==omega and M.det()==1 and M[:,2]==S.eye(5)[:,2]
    rt=[V.combine({i:F(v) for i,v in row.items()},E) for row in (R1,R2)]
    assert all(not any(P.linearized(a,b)) for a,b in combinations_with_replacement(rt,2))

    t=S.Symbol('t');row=curve(t);qt=polynomial_tensor(row,t,E)
    assert len(row)==79 and max(S.degree(v,t) for v in row.values())==4
    assert not any(P.linearized(qt,qt))
    G.A.equal(curve(0),G.family('F',1,-S.Rational(3,2)))
    # For t=s^2 this coefficient operation is an actual G pullback.
    s=S.Symbol('s',nonzero=True)
    diagonal=S.diag(s,s,s,1/s,1/s)
    intermediate={}
    for d,r in enumerate(transformed_directions(),1):
        for i,c in r.items():intermediate[i]=intermediate.get(i,0)+s**(2*d)*c
    G.A.equal(G.A.pullback(diagonal,intermediate,s),curve(s*s))

    q0={i:F(str(v)) for i,v in curve(0).items()};tensor0=V.combine(q0,E)
    D,dcert=G.rank_witness([P.sparse_column(P.linearized(tensor0,e)) for e in E])
    orows=[ec(P.lie_derivative(field,tensor0)) for field in lie]+[q0]
    H,hcert=G.rank_witness(orows)
    hcert=deepcopy(hcert)
    assert (len(D),len(H))==(109,14)
    normals=[]
    linear={i:F(str(v)) for i,v in G.DATA['F']['linear'].items()}
    for r in [linear]+D.relations:
        if H.add(r,16+len(normals))[0]:normals.append(r)
    assert len(normals)==3
    full,fullcert=G.rank_witness(orows+normals+[{i:F(1)} for i in D.selected])
    assert len(full)==126
    derivative={i:F(str(S.diff(v,t).subs(t,0))) for i,v in row.items()
                if S.diff(v,t).subs(t,0)!=0}
    rem,projection=H.solve(derivative);assert not rem
    assert [projection.get(i,F(0)) for i in (16,17,18)]==[F(1),F(-2),F(3)]

    # The other two curves and the actual dual-number ribbon, at the origin.
    fp=FP.curve(t);extra=FP.extra_kernel(t)
    G.A.equal({i:S.diff(v,t).subs(t,0) for i,v in fp.items()},
              {i:S.Rational(str(v)) for i,v in normals[1].items()})
    n0={i:S.sympify(v).subs(t,0) for i,v in extra.items()}
    expected={}
    for i in set(normals[0])|set(normals[2]):
        expected[i]=S.Rational(str(normals[2].get(i,0)))+S.Rational(str(normals[0].get(i,0)))/6
    G.A.equal(n0,expected)
    fpp=FP.polynomial_tensor(fp,2*(t-1),t,E)
    ep=FP.polynomial_tensor(extra,48*(t-1)**2,t,E)
    assert not any(P.linearized(fpp,fpp)) and not any(P.linearized(fpp,ep))
    nf=V.combine(normals[0],E)
    assert not any(P.linearized(tensor0,nf)) and not any(P.linearized(nf,nf))
    tangent_basis=S.Matrix([[1,1,0],[0,-2,1],[0,3,0]])
    ribbon_vector=S.Matrix([S.Rational(1,6),0,1])
    ribbon_coefficients=tangent_basis.inv()*ribbon_vector
    assert list(ribbon_coefficients)==[-S.Rational(1,6),S.Rational(1,3),S.Rational(2,3)]

    # Exact full quadratic obstruction, including witnesses for BOTH generators.
    residuals={};lifts=[]
    nt=[V.combine(n,E) for n in normals]
    for i,j in combinations_with_replacement(range(3),2):
        col=P.sparse_column(P.linearized(nt[i],nt[j]))
        if i==j:col={k:c/2 for k,c in col.items()}
        rem,lift=D.solve(col)
        for key,c in rem.items():residuals.setdefault(key,{})[i,j]=c
        lifts.append({'monomial':[i,j],'image_lift':G.encode(lift)})
    ordered=sorted(residuals.items());obs=L.Span()
    for k,(_,r) in enumerate(ordered):obs.add(r,k)
    assert len(obs)==2
    desired=[{(0,1):F(18),(1,2):F(-3),(2,2):F(2)},
             {(0,2):F(3),(2,2):F(-1)}]
    witnesses=[]
    for r in desired:
        rem,comb=obs.solve(r);assert not rem;witnesses.append(G.encode(comb))
    x0,x1,x2,U,VV,W=S.symbols('x0 x1 x2 U V W')
    old=[18*x0*x1-3*x1*x2+2*x2*x2,3*x0*x2-x2*x2]
    sub={x0:U/2+VV,x1:W-2*VV,x2:3*VV}
    assert [S.expand(f.subs(sub)) for f in old]==[S.expand(9*W*(U+VV)-18*U*VV),S.Rational(9,2)*U*VV]
    jac=[U*VV,W*(U+VV)]
    primary=[[VV,W],[U,W],[U+VV,U**2]]
    both=intersection(primary[0],primary[1],(U,VV,W))
    whole=intersection(both,primary[2],(U,VV,W))
    assert S.groebner(whole,U,VV,W).polys==S.groebner(jac,U,VV,W).polys
    gb=S.groebner(jac,U,VV,W)
    assert gb.reduce((U*W)**2)[1]==0
    assert gb.reduce(U*(U*W))[1]==0 and gb.reduce(VV*(U*W))[1]==0

    # A regular full Poisson point gives the new component and its general group.
    sample=S.Integer(1)
    rr={i:F(str(v.subs(t,sample))) for i,v in row.items() if v.subs(t,sample)!=0}
    qq=V.combine(rr,E)
    ds,jcert=G.rank_witness([P.sparse_column(P.linearized(qq,e)) for e in E])
    oo=[ec(P.lie_derivative(field,qq)) for field in lie]
    gg,gcert=G.rank_witness(oo);hh,hcert1=G.rank_witness(oo+[rr])
    deriv={i:F(str(S.diff(v,t).subs(t,sample))) for i,v in row.items()
           if S.diff(v,t).subs(t,sample)!=0}
    fam,famcert=G.rank_witness(oo+[rr,deriv])
    assert (len(ds),len(gg),len(hh),len(fam))==(111,13,14,15)

    # The exact character of the connected stabilizer and its full normalizer.
    vw=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0)]
    sw=[tuple(vw[i][k]+vw[j][k] for k in range(3)) for i,j in G.A.C.SECTION_PAIRS]
    chars=[tuple(sum(sw[j][k] for j in four)-(2 if k==2 else 0)
                 for k in range(3)) for four in G.A.C.FOURS]
    chi=(1,2,-1)
    fixed=[i for i,c in enumerate(chars) if c==(0,0,0) or
           all(c[k]*chi[2]==c[2]*chi[k] for k in range(2))]
    assert fixed==TORUS_FIXED
    assert chars[11]==chars[21]==chi and chars[90]==tuple(-c for c in chi)
    assert all(chars[i]==(0,0,0) for i in fixed if i not in (11,21,90))
    weyl=[]
    for perm in permutations(range(2)):
        for signs in product((-1,1),repeat=2):
            image=(signs[0]*chi[perm[0]],signs[1]*chi[perm[1]],chi[2])
            if image==chi or image==tuple(-c for c in chi):weyl.append([list(perm),list(signs)])
    assert weyl==[[[0,1],[1,1]]]
    a,b=S.symbols('a b',nonzero=True)
    torus=S.diag(a,b,a*b*b,1/a,1/b)
    standard={i:S.Integer(R1.get(i,0))+t*S.Integer(R2.get(i,0))
              for i in set(R1)|set(R2)}
    G.A.equal(G.A.pullback(torus,standard,a*b*b),standard)
    assert standard[19]==-1 and standard[11]==4
    # A nonzero weight-zero anchor forces the H scalar to be 1; E11 forces chi=1.

    # The full nonzero-u locus is H-conjugate to u=1.
    tau=S.Symbol('tau',nonzero=True);scaling=S.diag(tau,tau,tau,1/tau,1/tau)
    for key,power in [('theta',-2),('constant',-4),('linear',-2)]:
        r={i:S.Rational(str(c)) for i,c in G.DATA['F'][key].items()}
        G.A.equal(G.A.pullback(scaling,r,tau),{i:tau**power*c for i,c in r.items()})

    # Full constant evaluation on one orbit, as in the existing dominance lemma.
    variables=S.symbols('a b c d e');point=dict(zip(variables,K.POINT))
    chart=R.chart_matrix(rr,E,variables);value=chart.subs(point)
    poly=lambda pp:sum(S.Rational(str(v))*S.prod(x**n for x,n in zip(variables,m[:5]))
                      for m,v in pp.items())
    matrices=[]
    for i in K.LINEAR_LIE_INDICES:
        field=S.Matrix([poly(pp) for pp in lie[i][:5]])
        matrices.append(field.jacobian(variables))
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    upper=lambda mm:S.Matrix([mm[i,j] for i,j in pairs])
    isotropy=S.Matrix.hstack(*[upper(m*value+value*m.T) for m in matrices])
    evaluation=upper(chart).jacobian(variables).subs(point)
    total=isotropy.row_join(evaluation);pivots=total.rref()[1]
    evaluation_data={'rank':len(pivots),'matrix_shape':list(total.shape),
                     'chart_point':K.POINT,'constant_Poisson_rank':int(value.rank())}
    if len(pivots)==10:
        evaluation_data.update({'selected_columns':list(pivots),
            'determinant':str(S.factor(total[:,list(pivots)].det())),
            'one_H_orbit_closure_contains_all_A10':True})
    assert value.rank()==4

    deps=[Path(__file__),Path(G.__file__),Path(G.C.C.__file__),Path(FP.__file__),Path(K.__file__),Path(R.__file__)]
    return {
        'date':'2026-12-08','version':'v0.42','field':'Q, completed over C',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
        'torus_standard_directions':[G.encode(R1),G.encode(R2)],
        'standard_directions_all_three_compatibility_brackets_zero':True,
        'conjugating_matrix':G.matrix_encode(M),
        'Euler_degeneration_weights':degeneration_weights(),
        'curve_full_Euler_coefficients':G.encode(row),
        'curve_degree':4,'curve_nonzero_Euler_coefficients':79,
        'all_parameter_full_Jacobi_identity':True,
        'group_pullback_identity_verified_for_t_equals_s_squared':True,
        'curve_zero':'Pi_F(1,-3/2)',
        'resonance_Jacobi_rank':dcert,'resonance_H_orbit_rank':hcert,
        'resonance_full_orbit_normal_image_rank':fullcert,
        'resonance_normal_Euler_coordinates':list(map(G.encode,normals)),
        'third_curve_tangent_orbit_and_normal_coordinates':G.encode(projection),
        'third_curve_tangent_normal_coordinates':['1','-2','3'],
        'ribbon_extra_kernel_at_zero_normal_coordinates':['1/6','0','1'],
        'ribbon_extra_kernel_at_zero_has_no_orbit_or_image_correction':True,
        'ribbon_full_Jacobi_identity_over_dual_numbers_verified':True,
        'three_curve_tangent_basis_columns':G.matrix_encode(tangent_basis),
        'ribbon_coordinates_relative_to_F_third_plus':['-1/6','1/3','2/3'],
        'quadratic_image_lifts':lifts,
        'full_quadratic_residual_rows':[{'Jacobi_key':[key[0],list(key[1])],
            'polynomial':encode_monomials(r)} for key,r in ordered],
        'quadratic_generator_combination_witnesses':witnesses,
        'quadratic_obstruction_generators':list(map(str,old)),
        'quadratic_linear_coordinate_change':{'x0':'U/2+V','x1':'W-2*V','x2':'3*V'},
        'entire_completion_for_all_nonzero_u':'C[[s1,...,s14,U,V,W]]/(U*V,W*(U+V))',
        'entire_completion_proof':'three actual immersed curves; actual dual-number ribbon transverse to both simple branches; simultaneous straightening; ideal containment; quadratic generators and Nakayama',
        'primary_decomposition':['(V,W)','(U,W)','(U+V,U^2)'],
        'branch_order':['C^F_15','C^{F,T}_15','C^{F,+}_15'],
        'branch_generic_multiplicities':[1,1,2],
        'full_dimension':15,'full_embedding_dimension':17,
        'Cohen_Macaulay_complete_intersection':True,'embedded_associated_primes':[],
        'Hilbert_Samuel_multiplicity':4,
        'nilradical':'(U*W), square-zero, annihilator (U,V)',
        'all_nonzero_u_H_conjugacy_scaling_rechecked':True,
        'regular_curve_sample_parameter':'1','sample_Euler_coordinates':G.encode(rr),
        'sample_Jacobi_rank':jcert,'sample_G_orbit_rank':gcert,'sample_H_orbit_rank':hcert1,
        'sample_H_and_curve_rank':famcert,
        'new_component':'C^{F,T}_{15}',
        'new_component_dimension':15,'new_component_generic_multiplicity':1,
        'generic_G_H_orbit_dimensions':[13,14],
        'generic_full_G_H_stabilizer':'T*=ker(a*b^2/rho) in the projective maximal torus',
        'torus_character':list(chi),'torus_fixed_Euler_indices':fixed,
        'full_Weyl_normalizer_subgroup':weyl,
        'fixed_linear_component_equations':[
            'x8','x7+2*x9-x10','x6+x10','x5+x10','x4+2*x9+x10',
            'x3+2*x9-2*x10','x1-x10','x0+2*x2'],
        'new_component_separation':'dimension and connected stabilizer; character (1,2,-1) is not Weyl-conjugate to (1,1,2) or (0,0,2)',
        'evaluation_dominance':evaluation_data,
        'finite_jet_stabilization_used_for_full_ideal':False,
        'formal_proof_assistant_used':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();data=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: entire positive F resonance (UV,W(U+V)); third polynomial curve; new skew-torus branch.')
