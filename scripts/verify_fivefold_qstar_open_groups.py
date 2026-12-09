#!/usr/bin/env python3
"""Full connected G/H stabilizers at the qstar open witness.

2026-12-10 / v0.50. Recompute all fifteen/sixteen infinitesimal action
columns, the complete torus centralizer in all 126 Euler coordinates,
projective sign quotient, unipotent and torus identities, normal weights,
and the induced affine action on the Casimir pencil. Exhaustion of group
components uses maximal-torus conjugacy and the projective weight argument
in the manuscript, not the Lie algebra alone.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_open as O

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_qstar_open_groups.json'
G,P,V,L,Q=O.G,O.P,O.V,O.L,O.Q


def matrix_encode(m):
    return [[str(S.factor(c)) for c in row] for row in m.tolist()]


def same_matrix(a,b):
    assert all(S.cancel(c)==0 for c in a-b)


def compute():
    E,_,_,lie=G.C.C.chart_model()
    row={i:S.Rational(str(c)) for i,c in O.AFFINE_POINT.items()}
    p=V.combine(O.AFFINE_POINT,E)
    euler=L.Span()
    for i,tensor in enumerate(E):euler.add(P.sparse_column(tensor),i)
    orbit=L.Span()
    for j,f in enumerate(lie):
        rem,coordinates=euler.solve(P.sparse_column(P.lie_derivative(f,p)))
        assert not rem
        orbit.add(coordinates,j)
    assert len(orbit)==12
    assert orbit.relations==[{0:Q(1)},{3:Q(1)},{14:Q(1),13:Q(10)}]
    grelations=list(orbit.relations)
    orbit.add(O.AFFINE_POINT,15)
    assert len(orbit)==12 and len(orbit.relations)==4
    assert orbit.relations[-1]=={15:Q(1),12:Q(1,2),13:Q(1,2)}

    N,M=S.zeros(5),S.zeros(5)
    N[0,1],N[4,3],M[0,3]=1,-1,1
    assert N*N==M*M==N*M==M*N==S.zeros(5)
    u,v=S.symbols('u v')
    unipotent=S.eye(5)+u*N+v*M
    G.A.equal(G.A.pullback(unipotent,row,S.Integer(1)),row)

    # Complete centralizer of T, before imposing x*w-y*z=1.
    x,y,z,w=S.symbols('x y z w')
    t,rho,lam=S.symbols('t rho lam',nonzero=True)
    matrix=S.zeros(5)
    matrix[0,0],matrix[0,3],matrix[3,0],matrix[3,3]=x,y,z,w
    matrix[1,1],matrix[2,2],matrix[4,4]=t,rho,1/t
    delta=x*w-y*z
    output=G.A.pullback(matrix,row,rho)
    relation=S.groebner([delta-1],x,y,z,w,order='lex')
    def mod_relation(f):
        num,den=S.cancel(f).as_numer_denom()
        # Denominators involve only nonzero torus parameters.
        num=S.Poly(num,x,y,z,w,domain=S.EX)
        return S.cancel(relation.reduce(num.as_expr())[1]/den)
    expected={32:-z/(rho*rho*t),118:w*w,103:-w/(rho*rho*t)}
    for i,value in expected.items():
        assert mod_relation(output[i]-value)==0
    # Euler32 forces z=0. SL2 then gives x*w=1; Euler118 and103 give
    # lambda*w^2=1 and rho^2*t=lambda*w, hence lambda=x^2,t=x/rho^2.
    xx,rr=S.symbols('x rho',nonzero=True)
    solved=matrix.subs({z:0,w:1/xx,x:xx,t:xx/rr**2,rho:rr},simultaneous=True)
    G.A.equal(G.A.pullback(solved,row,rr),{i:c/xx**2 for i,c in row.items()})
    torus=solved.subs(y,0)
    same_matrix(torus*N*torus.inv(),rr**2*N)
    same_matrix(torus*M*torus.inv(),xx**2*M)
    same_matrix(torus.subs({xx:-xx,rr:-rr},simultaneous=True),-torus)

    # Faithful quotient coordinates a=x/rho, b=rho^2, displayed projectively.
    a,b=S.symbols('a b',nonzero=True)
    faithful=S.diag(a,a/b,1,1/(a*b),1/a)
    same_matrix(faithful.subs({a:xx/rr,b:rr**2},simultaneous=True),torus/rr)
    same_matrix(faithful*N*faithful.inv(),b*N)
    same_matrix(faithful*M*faithful.inv(),a*a*b*M)
    tt,ss=S.symbols('t s',nonzero=True)
    gt=S.diag(1,tt**2,1/tt,1,tt**-2)
    ht=S.diag(ss,ss,1,1/ss,1/ss)
    G.A.equal(G.A.pullback(gt,row,1/tt),row)
    G.A.equal(G.A.pullback(ht,row,S.Integer(1)),{i:c/ss**2 for i,c in row.items()})
    same_matrix(gt*N*gt.inv(),tt**-2*N)
    same_matrix(gt*M*gt.inv(),M)
    # Only a projective translate could permit inversion of the G torus.
    weights=[0,2,-1,0,-2]
    translations=[c for c in range(-5,6) if sorted([-w+c for w in weights])==sorted(weights)]
    assert not translations

    normal_weights=[(0,2),(4,4),(-1,1),(2,2),(-1,1),(-2,0),(1,1),(2,0),(0,0),(-3,-1)]
    for normal,(wt,ws) in zip(O.NORMAL,normal_weights):
        normal={i:S.Rational(str(c)) for i,c in normal.items()}
        G.A.equal(G.A.pullback(gt,normal,1/tt),{i:c*tt**wt for i,c in normal.items()})
        G.A.equal(G.A.pullback(ht,normal,S.Integer(1)),{i:c*ss**(ws-2) for i,c in normal.items()})

    # Quotient infinitesimal U action, using all126 tangent coordinates.
    tangent=L.Span()
    for j,f in enumerate(lie):tangent.add(P.sparse_column(P.lie_derivative(f,p)),j)
    for j,n in enumerate(O.NORMAL):tangent.add(P.sparse_column(V.combine(n,E)),15+j)
    nil_report={}
    for field_index,expected_action in [(0,{0:{3:Q(-1)},2:{6:Q(1)},8:{7:Q(-2)}}),(3,{})]:
        action=[]
        for j,n in enumerate(O.NORMAL):
            image=P.lie_derivative(lie[field_index],V.combine(n,E))
            rem,c=tangent.solve(P.sparse_column(image));assert not rem
            c={i-15:v for i,v in c.items() if i>=15}
            assert c==expected_action.get(j,{})
            action.append(G.encode(c))
        nil_report[str(field_index)]=action
    assert not any(P.linearized(V.combine(O.NORMAL[8],E),V.combine(O.NORMAL[8],E)))

    # Projective pencil action, directly from the full Pluecker chart.
    ca,cb,cc,cd,ce=S.symbols('A B C D E')
    chart=S.Matrix([[ca,cb],[cb,cc],[cd,ce],[1,0],[0,1]])
    def casimir(rows):
        p03,p13,p23,p34=[rows.extract(pair,[0,1]).det() for pair in [(0,3),(1,3),(2,3),(3,4)]]
        return S.factor((p03*p34-p23*p23/2)/(p13*p34))
    h=casimir(chart)
    assert S.cancel(h-(cb+ce**2/2)/cc)==0
    assert S.cancel(casimir(unipotent*chart)-(h+u))==0
    assert S.cancel(casimir(gt*chart)-tt**-2*h)==0
    assert S.cancel(casimir(faithful*chart)-b*h)==0
    return {
      'version':'v0.50','date':'2026-12-10','all_126_Euler_coordinates_used':True,
      'point':G.encode(O.AFFINE_POINT),'G_H_orbit_dimensions':[12,12],
      'G_Lie_kernel':list(map(G.encode,grelations)),
      'H_Lie_kernel':list(map(G.encode,orbit.relations)),
      'N_matrix':matrix_encode(N),'M_matrix':matrix_encode(M),
      'unipotent_is_Ga2':True,'all_Euler_unipotent_fixed':True,
      'complete_T_centralizer':matrix_encode(matrix),
      'centralizer_relation':'x*w-y*z=1',
      'all_centralizer_Euler_coefficients':G.A.encode(output),
      'forcing_Euler_coefficients':[32,118,103],
      'forced_conditions':['z=0','w=1/x','lambda=x^2','t=x/rho^2'],
      'solved_centralizer_matrix':matrix_encode(solved),
      'full_G_stabilizer':'Ga2 semidirect Gm; weights -2,0; connected',
      'full_H_stabilizer':'Ga2 semidirect Gm2; weights b,a^2*b; connected',
      'full_group_exhaustion':'maximal torus conjugacy, projective inversion excluded, complete centralizer coefficients',
      'projective_quotient':'(x,rho)~(-x,-rho); faithful a=x/rho,b=rho^2',
      'faithful_H_torus_matrix':matrix_encode(faithful),'H_multiplier':'a^2*b',
      'G_torus_matrix':matrix_encode(gt),
      'projective_G_torus_weights':weights,'inverting_projective_weight_translations':translations,
      'normal_pullback_weights_T_t_R_s':list(map(list,normal_weights)),
      'normal_infinitesimal_unipotent_actions':nil_report,
      'N8_affine_line_is_exact_Poisson':True,
      'Casimir':'(b+e^2/2)/c=(p03*p34-p23^2/2)/(p13*p34)',
      'Casimir_U_action':'h -> h+u','Casimir_G_torus_action':'h -> t^-2*h',
      'Casimir_H_torus_action':'h -> b*h',
      'all_nonzero_scalar_multiples_G_isomorphic':True,
      'full_local_ring_not_inferred_from_fixed_or_weight_spaces':True}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();data=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:assert data==json.loads(CERTIFICATE.read_text())
    print('PASS: full connected open-point G/H stabilizers; all126 centralizer action; normal weights; affine Casimir action.')

if __name__=='__main__':main()
