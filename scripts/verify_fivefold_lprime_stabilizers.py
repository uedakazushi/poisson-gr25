#!/usr/bin/env python3
"""Full G/H stabilizers on the dense orbit of the new L-prime component.

The source is reconstructed from the actual four-parameter positive branch.
All 126 intrinsic Jacobi directions, all G directions, and the scalar are
retained.  A symplectic coordinate change gives a sparse canonical tensor
with identity stabilizer diag(t,t^2,1,t^-1,t^-2).  Its five distinct weights
force the entire normalizer to be diagonal or simultaneous inversion.
Every Euler coefficient of both components is computed, and the surviving
groups are verified without discarding the central sign quotient.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_ef_global as G

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_lprime_stabilizers.json'
P,V,L,Q=G.P,G.V,G.L,G.Q


def branch_coordinates(t,z,v,r):
    """The complete positive coordinates of D_Lprime, in their fixed order."""
    t,z,v,r=map(S.sympify,(t,z,v,r))
    values={0:8*z-8*v-48*r+8*t,1:v+6*r,2:-v-6*r,
            3:-3*z+v+5*r,5:z,8:-6*r,11:3*t-v-r,
            12:2*v+12*r,13:r,15:v,16:r,19:t,22:-t*z-6*r*r}
    return [S.expand(values.get(i,S.Integer(0))) for i in range(25)]


def canonical_row():
    """The canonical tensor q_Lprime, in all nonzero Euler coordinates."""
    return {i:S.Rational(c) for i,c in {
        5:'-16/25',29:-16,31:'-32/25',45:4,50:200,52:4,
        62:8,77:4,82:4,93:-4,95:4,113:400}.items()}


def change_of_basis():
    """A determinant-one omega-preserving source-to-canonical pullback."""
    return S.Matrix([
        [0,0,0,-S.Rational(5,4),S.Rational(1,4)],
        [-S.Rational(1,5),-1,0,0,0],
        [-S.Rational(2,5),-2,1,S.Rational(5,2),1],
        [1,1,0,0,0],[0,0,0,S.Rational(5,4),-S.Rational(5,4)]])


def torus(t):
    return S.diag(t,t*t,1,1/t,1/(t*t))


def inversion():
    """A rational projective involution; i*K preserves omega."""
    return S.Matrix([[0,0,0,1,0],[0,0,0,0,-S.Rational(2,625)],
                     [0,0,1,0,0],[1,0,0,0,0],
                     [0,-S.Rational(625,2),0,0,0]])


def matrix_equal(left,right):
    assert left.shape==right.shape
    assert all(S.cancel(c)==0 for c in left-right)


def compute():
    E,weights,bases,D0,N1,N2=G.C.local_basis()
    _,_,_,lie=G.C.C.chart_model()
    point=[Q(str(c)) for c in branch_coordinates(0,0,0,1)]
    source,_=G.B.reconstruct_with_derivative(
        point,[Q(0)]*25,E,weights,bases[0],D0,N1,N2)
    assert not any(P.linearized(source,source))
    coordinate_span=L.Span()
    for i,e in enumerate(E):coordinate_span.add(P.sparse_column(e),i)
    rem,source_row=coordinate_span.solve(P.sparse_column(source))
    assert not rem
    omega=S.zeros(5)
    omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    change=change_of_basis()
    assert change.T*omega*change==omega and change.det()==1
    row=canonical_row()
    G.A.equal(G.A.pullback(change,{i:S.Rational(str(c)) for i,c in source_row.items()},S.Integer(1)),row)
    tensor=V.combine({i:Q(str(c)) for i,c in row.items()},E)
    assert not any(P.linearized(tensor,tensor))
    _,jacobian=G.rank_witness([P.sparse_column(P.linearized(tensor,e)) for e in E])
    orbit_columns=[P.sparse_column(P.lie_derivative(field,tensor)) for field in lie]
    _,gorbit=G.rank_witness(orbit_columns)
    _,horbit=G.rank_witness(orbit_columns+[P.sparse_column(tensor)])
    assert (jacobian['rank'],gorbit['rank'],horbit['rank'])==(111,14,15)

    a,b,rho,t=S.symbols('a b rho t',nonzero=True)
    diagonal=S.diag(a,b,rho,1/a,1/b)
    W=S.Matrix([[0,0,0,1,0],[0,0,0,0,1],[0,0,1,0,0],
                [-1,0,0,0,0],[0,-1,0,0,0]])
    matrix_equal(diagonal.T*omega*diagonal,omega)
    assert S.cancel(diagonal.det()-rho)==0
    assert W.T*omega*W==omega and W.det()==1
    J=S.diag(1,2,0,-1,-2)
    matrix_equal(diagonal*J*diagonal.inv(),J)
    assert W*J*W.inv()==-J
    G.A.equal(G.A.pullback(torus(t),row,S.Integer(1)),row)
    assert torus(t).diff(t).subs(t,1)==J
    assert len(J.eigenvals())==5
    # The only possible nonzero scale of this Lie line is +/-1.
    spectrum={S.Integer(-2),S.Integer(-1),S.Integer(0),S.Integer(1),S.Integer(2)}
    possible={c for c in spectrum if c and {c*x for x in spectrum}==spectrum}
    assert possible=={S.Integer(1),S.Integer(-1)}

    core=(45,52,62,77,82,93,95)
    output={}
    for name,matrix in [('centralizer',diagonal),('inversion',W*diagonal)]:
        out=G.A.pullback(matrix,row,rho)
        sign=1 if name=='centralizer' else -1
        ratios={i:S.Integer(sign) for i in core}
        ratios[29]=rho**-2
        for i in (5,31):ratios[i]=(a*a/(b*rho) if sign==1 else -625*a*a/(2*b*rho))
        for i in (50,113):ratios[i]=(b/(a*a*rho) if sign==1 else 2*b/(625*a*a*rho))
        G.A.equal(out,{i:S.cancel(row[i]*ratios[i]) for i in row})
        output[name]={'all_Euler_coefficients':G.encode(out),
                      'all_nonzero_coefficient_ratios':G.encode(ratios),
                      'selected_necessity_indices':[45,29,5],
                      'forced_multiplier':sign}

    for rr in (S.Integer(1),S.Integer(-1)):
        sub={rho:rr,b:rr*a*a}
        out={i:S.cancel(c.subs(sub,simultaneous=True)) for i,c in
             G.A.pullback(diagonal,row,rho).items()}
        G.A.equal(out,row)
        matrix_equal(diagonal.subs(sub,simultaneous=True),rr*torus(rr*a))
    K=inversion()
    assert K*K==S.eye(5) and K.T*omega*K==-omega
    lift=S.I*K
    assert lift.T*omega*lift==omega and lift.det()==S.I
    G.A.equal(G.A.pullback(lift,row,S.I),{i:-c for i,c in row.items()})
    matrix_equal(K*torus(t)*K,torus(1/t))
    for rr in (S.I,-S.I):
        sub={rho:rr,b:-S.Rational(625,2)*rr*a*a}
        out={i:S.cancel(c.subs(sub,simultaneous=True)) for i,c in
             G.A.pullback(W*diagonal,row,rho).items()}
        G.A.equal(out,{i:-c for i,c in row.items()})
        matrix_equal((W*diagonal).subs(sub,simultaneous=True),rr*K*torus(rr*a))

    sources=[Path(__file__),Path(G.__file__),Path(G.C.__file__),
             Path(G.C.C.__file__),Path(G.A.__file__),Path(G.B.__file__)]
    return {'version':'v0.41','date':'2026-12-08','field':'Q; Q(i) for normalized inversion lifts',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'source_branch_parameters_t_z_v_r':[0,0,0,1],
        'source_positive_coordinates':list(map(str,point)),
        'source_full_Euler':G.encode(source_row),'symplectic_change':G.matrix_encode(change),
        'canonical_full_Euler':G.encode(row),'all_intrinsic_Jacobi_coefficients_zero':True,
        'full_Jacobian_certificate':jacobian,'G_orbit_certificate':gorbit,'H_orbit_certificate':horbit,
        'full_tangent_dimension':15,'G_H_orbit_dimensions':[14,15],
        'identity_stabilizer_generator':G.matrix_encode(J),
        'identity_stabilizer_torus':G.matrix_encode(torus(t)),
        'five_distinct_eigenvalues':[-2,-1,0,1,2],
        'only_Lie_line_scalings':[1,-1],
        'normalizer_exhaustion_uses_five_eigenlines_and_manuscript_proof':True,
        'full_normalizer_components':{'centralizer':G.matrix_encode(diagonal),'inversion':G.matrix_encode(W*diagonal)},
        'all_Euler_actions':output,
        'entire_normalizer_solutions':{
            'centralizer':{'multiplier':'1','rho_squared':'1','b':'rho*a^2'},
            'inversion':{'multiplier':'-1','rho_squared':'-1','b':'-625*rho*a^2/2'}},
        'all_surviving_normalizer_solutions_verified_in_all_Euler_coefficients':True,
        'projective_central_sign_quotient_checked':True,
        'projective_inversion_matrix':G.matrix_encode(K),
        'inversion_omega_multiplier':'-1','normalized_inversion_lift':G.matrix_encode(lift),
        'inversion_lift_determinant_character':'I',
        'inversion_is_projective_involution':True,'inversion_inverts_torus':True,
        'inversion_Poisson_multiplier':'-1',
        'full_G_stabilizer':'Gm','full_H_stabilizer':'Gm semidirect mu2, inversion action',
        'H_stabilizer_scalar_image':'mu2',
        'nonzero_scalar_G_isomorphism_condition':'lambda^2 = mu^2',
        'dense_H_orbit_G_geometric_quotient':'Gm, coordinate lambda^2',
        'independent_separation_from_L':'five distinct eigenvalues versus multiplicities 2,1,2',
        'independent_separation_from_V':'semisimple versus nilpotent identity stabilizer',
        'all_dense_orbit_points_covered_by_conjugation':True,
        'boundary_stabilizers_not_asserted':True,'formal_proof_assistant_used':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: Lprime dense orbit has full Gm and Gm-semidirect-mu2 stabilizers; scalar moduli lambda^2.')
