#!/usr/bin/env python3
"""Exact constant intersections of the two new sixteen-dimensional components.

All ten constant coefficients and all five chart variables are retained.
The first intersection is a rank-one 3 by 3 determinantal variety times A1.
The second is the prime complete intersection of two vertical Pfaffians.
The manuscript proves the full point-stabilizer evaluation argument and the
nonnegative-grading lemma for scheme intersections with reduced components.
This does not identify primary thickenings in the whole Poisson scheme.
"""
from argparse import ArgumentParser
from hashlib import sha256
from flint import fmpq_mat
from itertools import combinations
from pathlib import Path
import json
import sympy as S
import flint
import verify_fivefold_e_zero_local as Z
import verify_fivefold_constant_core as K
import fivefold_e_zero_second_model as SECOND
G=Z.G
P,V,F=G.P,G.V,G.Q
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_e_zero_constants.json'

def incidence(matrix):
    A,B,C=matrix[0,1],matrix[0,2],matrix[1,2]
    D,E,F0=matrix[0,3],matrix[0,4],matrix[1,3]
    G0,H,I=matrix[1,4],matrix[2,3],matrix[2,4]
    return S.Matrix([[A,-F0,D],[B,-H-G0,E+F0],[C,-I,G0]])

def full_family(Euler,parameters):
    context=flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)))
    row=Z.positive_family(*parameters)
    polynomial={i:context.from_dict({mon:F(str(c)) for mon,c in
                S.Poly(S.expand(v),*parameters,domain=S.QQ).terms()})
                for i,v in row.items()}
    q=V.combine(polynomial,Euler)
    A,B,C=[P.entry(q,i,j) for i,j in [(0,1),(0,2),(1,2)]]
    D,E,F0,G0,H,I=[P.entry(q,i,j) for i,j in [(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)]]
    neg=lambda p:{m:-c for m,c in p.items()}
    M=[[A,neg(F0),D],[B,neg(P.add(H,G0)),P.add(E,F0)],[C,neg(I),G0]]
    for i,j in combinations(range(3),2):
        for k,l in combinations(range(3),2):
            assert not P.add(P.mul(M[i][k],M[j][l]),P.mul(M[i][l],M[j][k]),-1)
    return {'all_three_parameters_and_all_five_chart_coordinates_retained':True,
            'all_nine_two_by_two_minors_identically_zero':True}

def covariance():
    A,B,C,D,E,F0,G0,H,I,J=S.symbols('A B C D E F G H I J')
    names=[A,B,C,D,E,F0,G0,H,I,J]
    q=S.zeros(5)
    for ij,c in zip([(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)],names):
        i,j=ij;q[i,j],q[j,i]=c,-c
    M=incidence(q)
    p,q0,r,s,lam,v0,v1=S.symbols('p q r s lambda v0 v1')
    g=S.Matrix([[p,q0],[r,s]])
    chart=K.linear_chart_GL2(g)
    chart[3:5,3:5]=lam*g
    rho=g.det()*S.Matrix([[p*p,p*q0,q0*q0],
                         [2*p*r,p*s+q0*r,2*q0*s],
                         [r*r,r*s,s*s]])
    right=S.diag(1,1,1)
    right[1:3,1:3]=lam*g.inv()
    diff=incidence(chart*q*chart.T)-rho*M*right
    assert all(S.cancel(v)==0 for v in diff)
    shear=S.eye(5)
    shear[3,0]=shear[4,1]=v0
    shear[3,1]=shear[4,2]=v1
    right_shear=S.Matrix([[1,v0,v1],[0,1,0],[0,0,1]])
    assert all(S.expand(v)==0 for v in incidence(shear*q*shear.T)-M*right_shear)
    minors=[S.expand(M[list(rows),list(cols)].det()) for rows in combinations(range(3),2)
            for cols in combinations(range(3),2)]
    pure=S.zeros(5);pure[0,1]=A;pure[0,2]=B;pure[1,2]=C
    pure[3,4]=J;pure=pure-pure.T
    image=shear*pure*shear.T
    assert incidence(image)==S.Matrix([A,B,C])*S.Matrix([[1,v0,v1]])
    # The map from the first nine constant coordinates to the nine M entries
    # is a linear isomorphism; J is an independent free coordinate.
    determinant=S.Matrix(list(M)).jacobian(names[:9]).det()
    assert determinant in [1,-1]
    return {'constant_order':list(map(str,names)),
        'incidence_matrix':[[str(v) for v in M.row(i)] for i in range(3)],
        'minor_order':'row pairs 01,02,12, then column pairs 01,02,12',
        'nine_defining_quadrics':list(map(str,minors)),
        'linear_coordinate_change_determinant':str(determinant),
        'GL2_left_factor':[[str(v) for v in rho.row(i)] for i in range(3)],
        'GL2_right_factor':[[str(v) for v in right.row(i)] for i in range(3)],
        'shear_right_factor':[[str(v) for v in right_shear.row(i)] for i in range(3)],
        'entire_GL2_vertical_scalar_and_shear_covariance':True,
        'pure_horizontal_plus_vertical_shear_outer_product':True,
        'variety':'A1_J times rank-at-most-one 3 by 3 matrices',
        'dimension':6,'irreducible':True,
        'full_H_saturation_upper_bound_uses_point_stabilizer_first_jet_and_density':True}


def second_matrix_normal(x,w,h):
    q=S.zeros(5)
    for i,j,v in [(0,2,1),(0,3,x),(2,4,w),(3,4,h)]:
        q[i,j],q[j,i]=v,-v
    return q


def second_pfaff(q,i,j,k,l):
    return S.expand(q[i,j]*q[k,l]-q[i,k]*q[j,l]+q[i,l]*q[j,k])


def second_covariance():
    values=S.symbols('A B C D E F G H I J')
    pairs=[(0,1),(0,2),(1,2),(0,3),(0,4),(1,3),(1,4),(2,3),(2,4),(3,4)]
    Q=S.zeros(5)
    for ij,v in zip(pairs,values):
        i,j=ij;Q[i,j],Q[j,i]=v,-v
    p,q,r,s,lam,v0,v1=S.symbols('p q r s lambda v0 v1')
    g=S.Matrix([[p,q],[r,s]])
    L=K.linear_chart_GL2(g);L[3:5,3:5]=lam*g
    ff=lambda m:S.Matrix([second_pfaff(m,0,1,2,3),second_pfaff(m,0,1,2,4)])
    assert all(S.expand(v)==0 for v in ff(L*Q*L.T)-g.det()**3*lam*g*ff(Q))
    shear=S.eye(5)
    shear[3,0]=shear[4,1]=v0
    shear[3,1]=shear[4,2]=v1
    assert all(S.expand(v)==0 for v in ff(shear*Q*shear.T)-ff(Q))
    return {'entire_GL2_vertical_scalar_covariance':'Pfaff -> det(g)^3 lambda g Pfaff',
            'entire_shear_covariance':'Pfaff -> Pfaff'}


def second_verify_semisimple_orbits():
    E,degrees,_,lie=G.C.C.chart_model()
    chart=S.symbols('a b c d e');eta=S.symbols('eta')
    def polynomial(p):
        return sum(S.Rational(str(v))*S.prod(x**n for x,n in zip(chart,m))
                   for m,v in p.items())
    jac=[S.Matrix([polynomial(p) for p in field[:5]]).jacobian(chart) for field in lie]
    pairs=list(combinations(range(5),2))
    monomials=[(0,0,0,0,0)]+[tuple(int(i==j) for i in range(5)) for j in range(5)]
    records=[]
    for name,x,w,h,rank in [('q_eta',1,1,eta,10),('one_mixed_zero_h',1,0,0,9),
                ('one_mixed_nonzero_h',1,0,1,10),('pure_horizontal',0,0,0,8),
                ('q_star',0,0,1,9)]:
        q=second_matrix_normal(x,w,h)
        assert second_pfaff(q,0,1,2,3)==second_pfaff(q,0,1,2,4)==0
        cols=[]
        for j in jac:
            action=-j*q-q*j.T
            cols.append([S.Poly(action[i,k],*chart).coeff_monomial(m)
                         for i,k in pairs for m in monomials])
        M=S.Matrix.hstack(*map(S.Matrix,cols))
        selected_columns=list(M.rref()[1]);assert len(selected_columns)==rank
        selected_rows=list(M[:,selected_columns].T.rref()[1]);assert len(selected_rows)==rank
        determinant=S.factor(M[selected_rows,selected_columns].det());assert determinant!=0
        if name=='q_eta':assert eta not in determinant.free_symbols
        linear_rank=M[:,K.LINEAR_LIE_INDICES].rank();assert linear_rank==rank-3
        records.append({'name':name,'x':str(x),'w':str(w),'h':str(h),
            'G_orbit_rank':rank,'L_orbit_rank':linear_rank,
            'selected_columns':selected_columns,'selected_rows':selected_rows,
            'determinant':str(determinant)})
    out=second_covariance()
    out['all_semisimple_Omega8_orbit_types']=records
    out['full_G_classification_uses_existing_theorem']='thm:fivefold-constant-semisimple-orbits'
    out['horizontal_semisimplicity_is_the_only_normal_form_hypothesis']=True
    return out


def first_representative(E,degrees,lie):
 a,b,c,d,e=chart=S.symbols('a b c d e')
 x,y,z=parameters=S.symbols('x y z');epsilon=S.Symbol('epsilon')
 row=Z.positive_family(x,y,z)
 tensor=G.V.combine(row,E)
 def polynomial(p):
  return S.expand(sum(S.sympify(str(v))*S.prod(t**k for t,k in zip(chart,m[:5])) for m,v in p.items()))
 def matrix(q):
  result=S.zeros(5)
  for i in range(5):
   for j in range(i+1,5):result[i,j]=polynomial(G.P.entry(q,i,j));result[j,i]=-result[i,j]
  return result
 full=matrix(tensor);source=full.subs({x:0,y:1,z:0})
 def incidence(m):
  return S.Matrix([[m[0,1],-m[1,3],m[0,3]],
                   [m[0,2],-m[2,3]-m[1,4],m[0,4]+m[1,3]],
                   [m[1,2],-m[2,4],m[1,4]]])
 curve_matrix=full.subs({y:1,z:0});im=incidence(curve_matrix)
 assert all(S.expand(v)==0 for v in im[:,2])
 assert all(S.expand(v)==0 for v in (b*x+72)*im[:,1]-e*x*im[:,0])
 # The dense rank-one locus is precisely the mixed-shear parameterization.
 aa,bb,cc,h,v0,v1=S.symbols('A B C h v0 v1')
 pure=S.zeros(5)
 for i,j,val in [(0,1,aa),(0,2,bb),(1,2,cc),(3,4,h)]:pure[i,j]=val;pure[j,i]=-val
 shear=S.eye(5);shear[3,0]=shear[4,1]=v0;shear[3,1]=shear[4,2]=v1
 moved=shear*pure*shear.T
 assert incidence(moved)==S.Matrix([aa,bb,cc])*S.Matrix([[1,v0,v1]])
 assert S.expand(moved[3,4]-h-aa*v0**2-bb*v0*v1-cc*v1**2)==0
 expected=S.zeros(5)
 for i,j,v in [(0,1,-4*b*(a-18)),(0,2,-4*(a*c-24*a+b*b-18*c)),(1,2,-4*b*(c-24)),(3,4,4*(d*e-8*d+6*e))]:expected[i,j]=v;expected[j,i]=-v
 assert all(S.expand(v)==0 for v in source-expected)
 point={a:S.Rational(1,96),b:0,c:0,d:S.Rational(-1,32),e:0}
 qstar=S.zeros(5);qstar[0,2]=qstar[3,4]=1;qstar[2,0]=qstar[4,3]=-1
 assert source.subs(point)==qstar
 pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
 upper=lambda M:S.Matrix([M[i,j] for i,j in pairs])
 linear=[]
 for ind in K.LINEAR_LIE_INDICES:
  vf=S.Matrix([polynomial(p) for p in lie[ind][:5]])
  ll=vf.jacobian(chart);assert not any(v.free_symbols for v in ll)
  linear.append(ll)
 orbit=S.Matrix.hstack(*[upper(ll*qstar+qstar*ll.T) for ll in linear])
 _,columns=orbit.rref();assert len(columns)==6
 _,rows=orbit[:,list(columns)].T.rref();assert len(rows)==6
 determinant=S.factor(orbit[list(rows),list(columns)].det());assert determinant!=0
 specialization=point|{x:0,y:1,z:0}
 evaluation=upper(full).jacobian(chart).subs(specialization)
 family=upper(full).jacobian(parameters).subs(specialization)
 complete=orbit.row_join(evaluation).row_join(family)
 assert complete.rank()==6
 # Entire 126-coordinate contraction path, reconstructed coefficient by coefficient.
 contracted=source.subs({v:point[v]+epsilon*v for v in chart},simultaneous=True).applyfunc(S.expand)
 coordinates=G.L.Span()
 for i,basis in enumerate(E):coordinates.add(G.P.sparse_column(basis),i)
 path={}
 for order in range(3):
  # Reconstruct the exact degree-by-degree global Euler tensor.
  sparse=[{} for _ in G.P.pairs]
  for k,(i,j) in enumerate(G.P.pairs):
   if j<5:
    poly=S.Poly(contracted[i,j].coeff(epsilon,order),*chart,domain=S.QQ)
    sparse[k]={tuple(powers)+(0,):G.Q(str(coefficient)) for powers,coefficient in poly.terms() if coefficient}
  rem,coefficients=coordinates.solve(G.P.sparse_column(sparse));assert not rem
  for i,coefficient in coefficients.items():path[i]=path.get(i,0)+S.Rational(str(coefficient))*epsilon**order
 assert all(S.expand(v)==0 for v in matrix(G.V.combine(path,E))-contracted)
 assert all(S.expand(v)==0 for v in G.P.sparse_column(G.P.linearized(G.V.combine(path,E),G.V.combine(path,E))).values())
 source_row=Z.positive_family(S.Integer(0),S.Integer(1),S.Integer(0))
 qstar_row={i:v.subs(epsilon,0) for i,v in path.items() if v.subs(epsilon,0)!=0}
 assert matrix(G.V.combine(qstar_row,E))==qstar
 return {'source':'positive_family(0,1,0)','source_Euler':G.encode(source_row),
  'source_chart_matrix':G.matrix_encode(source),'evaluation_point':[str(point[v]) for v in chart],
  'constant_representative':'e_a wedge e_c + e_d wedge e_e','constant_representative_Euler':G.encode(qstar_row),
  'constant_representative_matrix':G.matrix_encode(qstar),'source_evaluation_equals_representative':True,
  'linear_Lie_indices':K.LINEAR_LIE_INDICES,'constant_pairs':[list(p) for p in pairs],
  'complete_L_plus_evaluation_plus_parameter_matrix':G.matrix_encode(complete),
  'complete_matrix_column_order':'7 linear L columns, 5 chart-evaluation columns, 3 positive-family columns',
  'complete_matrix_rank':6,'minor_rows':list(rows),'minor_columns':list(columns),'minor_determinant':str(determinant),
  'contraction_chart_formula':'source(xi + epsilon * chart)','contraction_Euler':G.encode(path),
  'contraction_chart_matrix':G.matrix_encode(contracted),'entire_contraction_Jacobi_verified':True,
  'contraction_uses_translation_and_uniform_scaling_with_Poisson_scalar':True,
  'L_orbit_dimension_of_constant_representative':6,
  'exact_intersection_with_reduced_component':'rank([[A,-F,D],[B,-H-G,E+F],[C,-I,G]]) <= 1; J free',
  'whole_first_curve_rank_one_identity_verified':True,
  'dense_rank_one_shear_parameterization_verified':True,
  'vertical_parameter_formula':'J=h+A*v0**2+B*v0*v1+C*v1**2',
  'upper_bound_extends_to_full_H_by_the_point_stabilizer_jet_lemma':True}



def rank(columns):
 keys=sorted(set().union(*(column.keys() for column in columns)))
 if not keys:return 0
 return fmpq_mat([[str(column.get(k,0)) for column in columns] for k in keys]).rank()


def qstar_analysis(E,degrees,lie):
    # Direct constant chart tensor, independently of its Euler row.
    q=[{P.Z:G.Q(1)} if ij in [(0,2),(3,4)] else {} for ij in P.pairs]
    assert q==V.combine({125:G.Q(1),103:G.Q(-1)},E)
    assert not any(P.linearized(q,q))
    columns=[P.sparse_column(P.linearized(q,basis)) for basis in E]
    full_rank=rank(columns)
    graded=[]
    for degree in range(5):
     selected=[column for column,d in zip(columns,degrees) if d==degree]
     rr=rank(selected);graded.append({'degree':degree,'domain':len(selected),'image_rank':rr,'kernel':len(selected)-rr})
    orbit_tensors=[P.lie_derivative(field,q) for field in lie]
    orbit=[P.sparse_column(tensor) for tensor in orbit_tensors]
    gdim=rank(orbit);hdim=rank(orbit+[P.sparse_column(q)])
    assert [126-full_rank,gdim,hdim]==[42,9,9]
    assert [r['kernel'] for r in graded]==[10,25,7,0,0]
    orbit_by_degree=[[] for _ in range(5)]
    for tensor,column in zip(orbit_tensors,orbit):
        support_degrees={sum(m) for entry in tensor for m in entry}
        assert len(support_degrees)<=1
        if support_degrees:
            degree=support_degrees.pop();assert 0<=degree<=4
            orbit_by_degree[degree].append(column)
    orbit_ranks=[rank(part) for part in orbit_by_degree]
    assert orbit_ranks==[6,3,0,0,0] and sum(orbit_ranks)==gdim
    assert rank(orbit_by_degree[0]+[P.sparse_column(q)])==orbit_ranks[0]
    normal_dimensions=[r['kernel']-rr for r,rr in zip(graded,orbit_ranks)]
    assert normal_dimensions==[4,22,7,0,0] and sum(normal_dimensions)==33
    a,b,c,d,e=map(P.variable,range(5))
    translation_fields=[[{P.Z:G.Q(1)} if i==j else {} for i in range(6)] for j in range(5)]
    torus_field=[P.scale(a,2),{},P.scale(c,-2),d,P.scale(e,-1),{}] if hasattr(P,'scale') else [P.add({},a,2),{},P.add({},c,-2),d,P.add({},e,-1),{}]
    assert all(not any(P.lie_derivative(f,q)) for f in translation_fields+[torus_field])
    # Chart action of the full residual linear stabilizer.
    t=S.symbols('t',nonzero=True)
    T=S.diag(t**2,1,t**-2,t,t**-1)
    W=S.Matrix([[0,0,S.I,0,0],[0,S.I,0,0,0],[S.I,0,0,0,0],[0,0,0,0,-S.I],[0,0,0,-S.I,0]])
    Q=S.zeros(5);Q[0,2]=Q[3,4]=1;Q[2,0]=Q[4,3]=-1
    assert T*Q*T.T==Q and W*Q*W.T==Q
    assert W**2==-S.eye(5) and W**4==S.eye(5)
    assert W*T*W.inv()==T.subs(t,1/t)
    # Actual five-dimensional symplectic representatives of those chart maps.
    zeta=(1+S.I)/S.sqrt(2);small=zeta*S.Matrix([[0,1],[1,0]])
    gw=S.zeros(5);gw[:2,:2]=small;gw[2,2]=-zeta;gw[3:5,3:5]=small.inv().T
    gt=S.diag(t,1/t,1,1/t,t)
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert (gw.T*omega*gw-omega).applyfunc(S.simplify)==S.zeros(5)
    assert S.simplify(gw.det()+zeta)==0
    assert gt.T*omega*gt==omega and gt.det()==1
    row={125:S.Integer(1),103:S.Integer(-1)}
    G.A.equal(G.A.pullback(gw,row,-zeta),row)
    G.A.equal(G.A.pullback(gt,row,S.Integer(1)),row)
    result={'Euler':[[125,'1'],[103,'-1']],'Jacobi_rank':full_rank,'T_G_H':[42,9,9],
     'graded_tangent':graded,'rank_method':'independent dense flint fmpq_mat over compressed chart targets',
     'graded_G_orbit_ranks':orbit_ranks,
     'all_nonzero_Lie_orbit_columns_are_degree_homogeneous':True,
     'scalar_direction_in_degree_zero_G_orbit':True,
     'graded_H_orbit_ranks':orbit_ranks,
     'graded_normal_tangent_dimensions':normal_dimensions,'normal_tangent_dimension':33,
     'G_stabilizer_identity_dimension':6,'five_translation_and_one_torus_fields_verified':True,
     'linear_torus_chart':G.matrix_encode(T),'order_four_generator_chart':G.matrix_encode(W),
     'order_four_generator_original':G.matrix_encode(gw),'order_four_generator_determinant':str(-zeta),
     'all_126_Euler_stabilizer_identities_verified':True,'W_square':'-identity of the five chart coordinates',
     'W_conjugates_torus_by':'t -> 1/t','full_G_stabilizer':'Ga^5 semidirect (Gm semidirect mu4)',
     'fullness_uses_existing_semisimple_horizontal_normalizer_theorem':True,
     'entire_local_ring_determined':False}
    return result


def constant_geometry():
    a,b,c,d,e,f,g,h,i,j=S.symbols('A B C D E F G H I J')
    names=(a,b,c,d,e,f,g,h,i,j)
    matrix=S.Matrix([[a,-f,d],[b,-h-g,e+f],[c,-i,g]])
    minors=[S.expand(matrix[list(rr),list(cc)].det())
            for rr in combinations(range(3),2) for cc in combinations(range(3),2)]
    equations=[a*h-b*f+c*d,a*i-b*g+c*e]
    basis=S.groebner(minors,*names,domain=S.QQ)
    assert all(basis.reduce(q)[1]==0 for q in equations)
    coefficients=[S.Poly(q,*names,domain=S.QQ) for q in minors]
    monomials=sorted(set().union(*(set(q.monoms()) for q in coefficients)))
    assert S.Matrix([[q.coeff_monomial(m) for m in monomials] for q in coefficients]).rank()==9
    derivative=S.Matrix(minors).jacobian(names)
    rank_one_point=dict.fromkeys(names,0);rank_one_point[a]=1
    assert derivative.subs(rank_one_point).rank()==4
    assert derivative.subs(dict.fromkeys(names[:9],0))==S.zeros(9,10)
    t=S.Symbol('t')
    powers=[1/(1-t)]
    for _ in range(4):powers.append(S.factor(t*S.diff(powers[-1],t)))
    hilbert=S.factor((powers[4]+6*powers[3]+13*powers[2]+12*powers[1]+4*powers[0])/4/(1-t))
    assert S.cancel(hilbert-(1+4*t+t*t)/(1-t)**6)==0
    omega_hilbert=S.factor((1-t*t)**2/(1-t)**10)
    assert S.cancel(omega_hilbert-(1+t)**2/(1-t)**8)==0
    q000=K.standard_constant(0,0,0)
    assert incidence(q000).det()==1
    counterexample=dict.fromkeys(names,0);counterexample[a]=counterexample[e]=counterexample[j]=1
    assert all(q.subs(counterexample)==0 for q in equations)
    assert matrix.subs(counterexample).rank()==2
    # U=xi^2 divides T=xi^2 eta at this point, but rank M is two.
    u,v=S.symbols('xi eta')
    quadratic=a*u*u+b*u*v+c*v*v
    cubic=d*u**3+(e+2*f)*u*u*v+(2*g+h)*u*v*v+i*v**3
    assert quadratic.subs(counterexample)==u*u and cubic.subs(counterexample)==u*u*v
    return {'constant_order':list(map(str,names)),
            'Xi6_nine_minimal_quadrics':list(map(str,minors)),
            'Xi6_Jacobian_rank_at_rank_one':4,
            'Xi6_Jacobian_zero_on_J_axis':True,
            'Xi6_Hilbert_series':str(hilbert),'Xi6_dimension':6,'Xi6_degree':6,
            'Xi6_singular_support':'A=B=C=D=E=F=G=H=I=0; J arbitrary',
            'Xi6_normal_CM_Gorenstein_uses_determinantal_theory':True,
            'Xi6_not_complete_intersection_at_singular_axis':True,
            'Omega8_equations':list(map(str,equations)),
            'Omega8_Hilbert_series':str(omega_hilbert),'Omega8_dimension':8,'Omega8_degree':4,
            'Omega8_singular_support':'A=B=C=0 and rank([[D,E],[F,G],[H,I]])<=1',
            'Omega8_singular_dimension':5,
            'Xi6_is_closed_subscheme_of_Omega8':True,
            'Q000_incidence_determinant':'1',
            'weaker_divisibility_and_vertical_conditions_do_not_define_Xi6':{
                'counterexample':{'A':'1','E':'1','J':'1'},'other_coefficients_zero':True,
                'quadratic':'xi**2','cubic':'xi**2*eta','rank_M':2},
            'prime_normal_complete_intersection_proof_for_Omega8_in_manuscript':True}


def compute():
    E,degrees,_,lie=G.C.C.chart_model()
    first=covariance()
    first['whole_positive_three_family']=full_family(E,S.symbols('x y z'))
    first['representative_and_lower_bound']=first_representative(E,degrees,lie)
    print('verified first intersection: all nine minors, full L covariance and qstar contraction',flush=True)
    second=SECOND.verify()
    print('verified second intersection: small entire family, full conjugacy, two Pfaffians and rank eight',flush=True)
    representative=qstar_analysis(E,degrees,lie)
    geometry=constant_geometry()
    semisimple_orbits=second_verify_semisimple_orbits()
    deps=[Path(__file__),Path(SECOND.__file__),Path(Z.__file__),Path(G.__file__),Path(K.__file__),Path(K.C.__file__)]
    return {'version':'v0.46','date':'2026-12-08',
            'field':'Q and rational function fields; Q(i,sqrt(2)) for qstar stabilizer lifts',
            'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in deps},
            'first_constant_intersection':first,'second_constant_intersection':second,
            'qstar_full_tangent_and_stabilizer':representative,'constant_geometry':geometry,
            'semisimple_orbits':semisimple_orbits,
            'scheme_intersections_with_reduced_components_use_nonnegative_grading':True,
            'both_new_components_exclude_Q000_and_full_A10':True,
            'both_new_components_contain_qstar':True,
            'fivefold_component_lower_bound_unchanged':35,
            'Q000_containment_certified_count_unchanged':32,
            'full_A10_containment_certified_count_unchanged':26,
            'full_Poisson_primary_thickenings_not_determined':True,
            'formal_proof_assistant_used':False}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: exact Xi6 and Omega8 constant intersections; both new components exclude Q000.')


if __name__=='__main__':
    main()
