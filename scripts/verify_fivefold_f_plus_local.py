#!/usr/bin/env python3
"""A generically doubled full component through the positive F resonance.

The exact rational curve q(t), an extra full Jacobi kernel N(t), and a
nonzero rational witness imply constant full tangent dimension 16 on a
nonempty open.  Actual smooth H-saturated curves, the full quadratic
obstruction (y^2), and divisibility prove the ENTIRE generic completion.
This does not determine the whole local ring at the resonance t=0.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_constant_core as K
import verify_fivefold_rho_leaves as R

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_f_plus_local.json'
P,V,L,F=G.P,G.V,G.L,G.Q


def curve(t):
    t=S.sympify(t)
    return {
        29:(t-2)/(2*(t-1)),32:-S.Rational(1,2),34:-S.Rational(1,2),
        35:-(t-1)/2,48:1/(2*(t-1)),50:-1/(2*(t-1)),51:-S.Rational(1,2),
        64:-S.Integer(1),69:1-t,89:1-t,94:S.Integer(1),
        107:t-1,108:t-1,109:t-1,116:S.Integer(1),118:-S.Integer(1),
        121:S.Integer(1),122:S.Integer(1),123:S.Integer(1)}


EXTRA_KERNEL = {
    5: '-(t - 1)/6',
    14: 't/(8*(t - 1))',
    17: '-(5*t - 4)/(24*(t - 1))',
    20: '-(3*t - 4)/12',
    25: '(t - 2)*(t + 1)/(12*(t - 1))',
    26: '(t**2 - 12*t + 16)/(48*(t - 1)**2)',
    27: '-t/(12*(t - 1))',
    28: 't*(t - 4)/(24*(t - 1))',
    29: '(t**3 + 8*t**2 - 39*t + 32)/(24*(t - 1)**2)',
    30: '(2*t - 3)/(6*(t - 1))',
    31: '-(t + 2)/12',
    32: '(t - 2)*(7*t - 26)/(48*(t - 1))',
    33: '-t/6',
    34: '-(3*t - 4)/(24*(t - 1))',
    35: '(t**2 - t + 4)/24',
    39: '-t/(24*(t - 1)**2)',
    42: '(t + 4)/(24*(t - 1))',
    44: '-t/(12*(t - 1))',
    45: '-t/12',
    46: '-(t + 2)/(12*(t - 1)**2)',
    47: '1/(6*(t - 1))',
    48: '-(t - 2)*(9*t - 10)/(48*(t - 1)**2)',
    49: '-1/(3*(t - 1))',
    50: '(2*t - 3)*(3*t - 4)/(24*(t - 1)**2)',
    51: '-(t - 4)/24',
    52: 't/12',
    53: 't*(2*t - 1)/(12*(t - 1))',
    54: 't/12',
    55: '(t - 2)/6',
    60: '-1/3',
    61: '-(7*t - 12)/(24*(t - 1))',
    63: '-t/4',
    64: '(t**2 - 8*t + 8)/(12*(t - 1))',
    65: '(t - 2)/2',
    66: 't*(t - 1)/6',
    67: '(t**2 - 3*t + 4)/4',
    69: 't - 1',
    70: '-(t - 2)*(t - 1)/6',
    74: 't/(6*(t - 1))',
    77: '-t/12',
    81: '(t - 4)/(6*(t - 1))',
    82: 't/12',
    83: '(t**2 - 9*t + 12)/(12*(t - 1))',
    86: '-(t - 2)/6',
    88: '(t - 2)/3',
    89: 't - 1',
    91: '(3*t - 4)/(24*(t - 1))',
    92: '-t/(4*(t - 1))',
    93: 't/12',
    95: '-t/12',
    96: '-(t - 1)/3',
    99: '-(t - 2)/6',
    104: '(t - 2)/6',
    105: '(t - 2)/6',
    106: '(t - 2)/6',
    115: '-(t - 2)/(6*(t - 1))',
    116: '-1',
    118: '1',
}

def extra_kernel(t):
    return {i:S.sympify(v,locals={'t':t}) for i,v in EXTRA_KERNEL.items()}


def polynomial_tensor(row,denominator,t,E):
    ctx=flint.fmpq_mpoly_ctx.get(('t',))
    values={i:ctx.from_dict({m:F(str(c)) for m,c in
            S.Poly(S.cancel(denominator*v),t,domain=S.QQ).terms()})
            for i,v in row.items()}
    return V.combine(values,E)


def compute():
    E,weights,_,lie=G.C.C.chart_model()
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    def ec(tensor):
        rem,row=coordinates.solve(P.sparse_column(tensor));assert not rem;return row
    t=S.Symbol('t')
    row,normal=curve(t),extra_kernel(t)
    free=[94,97,101,102,103,109,111,112,113,118,119,121,122,123,124,125]
    assert all(S.cancel(normal.get(i,0)-(1 if i==118 else 0))==0 for i in free)
    qpoly=polynomial_tensor(row,2*(t-1),t,E)
    npoly=polynomial_tensor(normal,48*(t-1)**2,t,E)
    assert not any(P.linearized(qpoly,qpoly))
    assert not any(P.linearized(qpoly,npoly))
    G.A.equal(curve(0),G.family('F',1,-S.Rational(3,2)))

    # The two-dimensional connected stabilizer, throughout t != 1.
    N=G.B.lie_matrix({3:1})+(t-1)*G.B.lie_matrix({1:1})
    M=G.B.lie_matrix({11:1,10:1})
    assert all(a*b==S.zeros(5) for a,b in combinations_with_replacement([N,M],2))
    assert M*N==S.zeros(5)
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    for a in (N,M):assert a.T*omega+omega*a==S.zeros(5)
    aa,bb=S.symbols('aa bb');group=S.eye(5)+aa*N+bb*M
    assert group.T*omega*group==omega and group.det()==1
    G.A.equal(G.A.pullback(group,row,S.Integer(1)),row)

    # The curve is exactly the doubled tangent axis in the original F slice.
    q0={i:F(str(v)) for i,v in curve(0).items()};tensor0=V.combine(q0,E)
    D0,_=G.rank_witness([P.sparse_column(P.linearized(tensor0,e)) for e in E])
    orbit0=L.Span()
    for i,field in enumerate(lie):orbit0.add(ec(P.lie_derivative(field,tensor0)),i)
    orbit0.add(q0,15)
    normals0=[]
    linear={i:F(str(v)) for i,v in G.DATA['F']['linear'].items()}
    for r in [linear]+D0.relations:
        if orbit0.add(r,16+len(normals0))[0]:normals0.append(r)
    assert len(normals0)==3
    G.A.equal({i:S.diff(v,t).subs(t,0) for i,v in row.items()},
              {i:S.Rational(str(v)) for i,v in normals0[1].items()})
    correction={i:S.factor(row.get(i,0)-S.Rational(str(q0.get(i,0)))
                             -t*S.Rational(str(normals0[1].get(i,0)))) for i in range(126)}
    correction={i:v for i,v in correction.items() if v!=0}
    assert set(correction)<=set(D0.selected)
    assert all(v.subs(t,0)==0 and S.diff(v,t).subs(t,0)==0 for v in correction.values())

    # A single exact witness and the symbolic extra kernel certify an open,
    # rather than deducing a generic rank upper bound from samples.
    sample=S.Rational(1,2)
    val=lambda r:{i:F(str(S.sympify(v).subs(t,sample))) for i,v in r.items()
                  if S.sympify(v).subs(t,sample)!=0}
    r=val(row);q=V.combine(r,E)
    drow={i:S.diff(v,t) for i,v in row.items()}
    derivative=val(drow);extra=val(normal)
    D,jcert=G.rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    orows=[ec(P.lie_derivative(field,q)) for field in lie]
    GG,gcert=G.rank_witness(orows)
    HH,hcert=G.rank_witness(orows+[r])
    family,famcert=G.rank_witness(orows+[r,derivative])
    kernel,kcert=G.rank_witness(orows+[r,derivative,extra])
    assert (len(D),len(GG),len(HH),len(family),len(kernel))==(110,13,14,15,16)
    assert [i for i in range(126) if i not in D.selected]==free
    full,fullcert=G.rank_witness(orows+[r,derivative,extra]+[{i:F(1)} for i in D.selected])
    assert len(full)==126
    normals=[derivative,extra]
    assert all(not any(P.linearized(q,V.combine(n,E))) for n in normals)
    residuals={};lifts=[]
    for i,j in combinations_with_replacement(range(2),2):
        col=P.sparse_column(P.linearized(V.combine(normals[i],E),V.combine(normals[j],E)))
        if i==j:col={k:c/2 for k,c in col.items()}
        rem,lift=D.solve(col)
        for key,c in rem.items():residuals.setdefault(key,{})[i,j]=c
        lifts.append({'monomial':[i,j],'image_lift':G.encode(lift)})
    obstruction=L.Span();ordered=sorted(residuals.items())
    for i,(_,rr) in enumerate(ordered):obstruction.add(rr,i)
    assert len(obstruction)==1
    assert all(set(rr)=={(1,1)} for _,rr in ordered)
    rem,combination=obstruction.solve({(1,1):F(1)});assert not rem

    # Evaluation dominance: one full H-orbit degenerates onto dense A10.
    variables=S.symbols('a b c d e');point=dict(zip(variables,K.POINT))
    chart=R.chart_matrix(r,E,variables)
    value=chart.subs(point)
    poly=lambda pp:sum(S.Rational(str(v))*S.prod(x**n for x,n in zip(variables,m[:5]))
                        for m,v in pp.items())
    matrices=[]
    for i in K.LINEAR_LIE_INDICES:
        field=S.Matrix([poly(pp) for pp in lie[i][:5]])
        matrices.append(field.jacobian(variables))
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    upper=lambda matrix:S.Matrix([matrix[i,j] for i,j in pairs])
    isotropy=S.Matrix.hstack(*[upper(m*value+value*m.T) for m in matrices])
    evaluation=upper(chart).jacobian(variables).subs(point)
    total=isotropy.row_join(evaluation)
    pivots=total.rref()[1];assert len(pivots)==10
    determinant=S.factor(total[:,list(pivots)].det());assert determinant!=0
    assert value.rank()==4
    sources=[Path(__file__),Path(G.__file__),Path(G.C.C.__file__),Path(K.__file__),Path(R.__file__)]
    return {
        'date':'2026-12-08','version':'v0.41','field':'Q(t), with exact rational witnesses',
        'direct_source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
        'curve_parameter_domain':'A1 minus {1}',
        'curve_full_Euler_coefficients':G.encode(row),
        'curve_zero_is_positive_F_resonance':'Pi_F(1,-3/2)',
        'all_parameter_full_Jacobi_identity':True,
        'extra_full_Jacobi_kernel_Euler_coefficients':G.encode(normal),
        'extra_kernel_identity_verified_over_Q_t':True,
        'extra_kernel_free_Euler_indices':free,
        'extra_kernel_free_coefficients':'N_118=1, all other listed free coefficients zero',
        'extra_kernel_common_denominator':'48*(t-1)^2',
        'original_resonance_slice_doubled_axis_normal':G.encode(normals0[1]),
        'original_resonance_slice_image_correction':G.encode(correction),
        'curve_has_exact_normal_coordinates':['0','t','0'],
        'stabilizer_pencil_matrices':[G.matrix_encode(N),G.matrix_encode(M)],
        'stabilizer_all_products_zero':True,
        'entire_unipotent_group_action_verified':True,
        'sample_parameter':'1/2','sample_Euler_coordinates':G.encode(r),
        'sample_Jacobi_rank':jcert,'sample_G_orbit_rank':gcert,'sample_H_orbit_rank':hcert,
        'sample_H_and_curve_rank':famcert,'sample_16_full_kernel_vectors_rank':kcert,
        'full_orbit_normal_image_basis_rank':fullcert,
        'sample_normal_order':['x=curve parameter','y=extra kernel'],
        'sample_normal_Euler_coefficients':list(map(G.encode,normals)),
        'sample_all_quadratic_image_lifts':lifts,
        'sample_quadratic_residual_rows':[
            {'Jacobi_key':[key[0],list(key[1])],'coefficient_of_y_squared':str(rr[1,1])}
            for key,rr in ordered],
        'y_squared_row_combination':G.encode(combination),
        'full_quadratic_obstruction_ideal':'(y^2)',
        'full_tangent_dimension_on_nonempty_open_containing_half':16,
        'generic_rank_upper_bound_uses_symbolic_kernel_not_sampling':True,
        'entire_completion_on_nonempty_open_containing_half':'C[[s1,...,s15,y]]/(y^2)',
        'entire_completion_proof':'actual smooth H-saturated curve; constant full tangent16 along it; divisibility by y^2; nonzero quadratic obstruction and Nakayama',
        'full_resonance_t_zero_completion_not_determined':True,
        'new_global_component':'C^{F,+}_{15}',
        'new_component_dimension':15,'new_component_generic_multiplicity':2,
        'generic_G_H_orbit_dimensions':[13,14],
        'generic_G_H_connected_stabilizer':'Ga^2',
        'separation_uses_dimension_connected_stabilizer_and_generic_multiplicity':True,
        'evaluation_dominance':{
            'chart_point':K.POINT,'linear_Lie_indices':K.LINEAR_LIE_INDICES,
            'matrix_shape':list(total.shape),'selected_columns':list(pivots),
            'nonzero_determinant':str(determinant),'constant_Poisson_rank':4,
            'full_A10_containment_uses_manuscript_contraction_lemma':True,
            'one_fixed_H_orbit_closure_suffices':True},
        'known_component_count_lower_bound':25,
        'known_dimension_distribution':{'21':1,'17':2,'16':5,'15':17},
        'known_rank_four_components_through_Q000':24,
        'known_components_containing_all_A10':18,
        'finite_jet_stabilization_used_for_full_ideal':False,
        'formal_proof_assistant_used':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();data=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: new generically doubled Ga2 component, full generic dual-number ring, all A10 containment; 25 components.')
