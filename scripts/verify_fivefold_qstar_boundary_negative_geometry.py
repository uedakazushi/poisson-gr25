#!/usr/bin/env python3
"""A new fifteen-dimensional component from the nonpositive boundary plane.

2026-12-10 / v0.53. Entire Jacobi and stabilizer identities are verified
on a rational two-parameter family. Its H saturation has dimension fifteen,
and the known full local dimension at b* proves that it is an entire global
component. Its generic G/H orbit dimensions 14/14 and nilpotent G stabilizer
separate it from all previously certified components. No generic multiplicity
or full primary decomposition is inferred from the nonpositive closed slice.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_groups as G
import verify_fivefold_qstar_boundary_intersection as B
import verify_fivefold_constant_core as CC

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_negative_geometry.json'
O,P,V,L,F = G.O,G.P,G.V,G.L,G.F


def family(a,c):
    return {85:1+3*a,103:S.Integer(-1),
        105:-2*(3*a+1)*c/(3*(a+1)**2*(3*a-1)),106:c/(3*(a+1)),
        108:c/(3*a-1),110:c*c/(3*(a+1)*(3*a-1)),115:S.Integer(1),
        116:a,118:1-2*a,120:c,121:S.Integer(-1)}


def polynomial_row(row,ctx,variables):
    return {i:ctx.from_dict({m:F(str(c)) for m,c in S.Poly(v,*variables).terms()})
            for i,v in row.items() if v}


def lie_euler_columns(q,coordinates,lie,a):
    result=[]
    for field in lie:
        raw=P.sparse_column(P.lie_derivative(field,q));by_degree={}
        for key,p in raw.items():
            for m,c in p.to_dict().items():by_degree.setdefault(m[0],{})[key]=c
        col={}
        for degree,part in by_degree.items():
            remainder,r=coordinates.solve(part)
            assert not remainder
            for i,c in r.items():col[i]=col.get(i,0)+S.Rational(str(c))*a**degree
        result.append(col)
    return result


def compute():
    E,_,_,lie=O.G.C.C.chart_model()
    a,c,s=S.symbols('a c s', nonzero=True)
    row=family(a,c);den=3*(a+1)**2*(3*a-1)
    assert den.subs(a,0)==-3
    cleared={i:S.cancel(den*v) for i,v in row.items()}
    ctx=flint.fmpq_mpoly_ctx.get(('a','c'))
    qpoly=V.combine(polynomial_row(cleared,ctx,(a,c)),E)
    assert not any(P.linearized(qpoly,qpoly))
    base=dict(O.AFFINE_POINT);base[115]=F(1)
    G.A.equal({i:v.subs({a:0,c:0}) for i,v in row.items()},G.symrow(base))
    sample=G.ratrow({i:v.subs({a:2,c:1}) for i,v in row.items()})
    q,derivative,coordinates,tangent,normals,linear=G.linear_data(sample,E,lie)
    assert linear['T_G_H_dimensions']==[18,14,14]
    assert linear['G_Lie_kernel']==[[[3,'1']]]
    velocity=G.ratrow({i:S.diff(v,a).subs({a:2,c:1}) for i,v in row.items()})
    orbit=[P.sparse_column(P.lie_derivative(v,q)) for v in lie]+[P.sparse_column(q)]
    _,augmented=O.compact_rank(orbit+[P.sparse_column(V.combine(velocity,E))])
    assert augmented['rank']==15
    N=G.F14.matrix_from_lie({3:F(1)})
    assert N.rank()==1 and N*N==S.zeros(5)
    assert N==S.eye(5)[:,0]*S.eye(5)[3,:]

    # Full quadratic cokernel at the sample, retained only as future input.
    from itertools import combinations_with_replacement
    quadratic_rows={}
    for i,j in combinations_with_replacement(range(len(normals)),2):
        raw=P.sparse_column(P.linearized(V.combine(normals[i],E),V.combine(normals[j],E)))
        remainder,_=derivative.solve(raw)
        for key,v in remainder.items():quadratic_rows.setdefault(key,{})[(i,j)]=v*(F(1,2) if i==j else F(1))
    xx=S.symbols('u0:4')
    quadrics=[S.expand(sum(S.Rational(str(v))*xx[i]*xx[j] for (i,j),v in r.items()))
             for r in L.reduced_rows(list(quadratic_rows.values()))]
    assert quadrics==[105*xx[0]*xx[2]+2*xx[2]*xx[3],xx[1]*xx[2],xx[2]**2]

    # Two independent full H stabilizers on the entire rational c=1 family.
    univ={i:S.cancel(v.subs(c,1)) for i,v in cleared.items()}
    ctxa=flint.fmpq_mpoly_ctx.get(('a',))
    uni_tensor=V.combine(polynomial_row(univ,ctxa,(a,)),E)
    columns=lie_euler_columns(uni_tensor,coordinates,lie,a)+[univ]
    relation=[S.Integer(0)]*16
    for j,v in {0:1/(12*a),1:1/(18*a*(a+1)**2*(3*a-1)),
                2:-(5*a+1)/(18*a*(a+1)**4*(3*a-1)),
                10:-(9*a+1)/(18*a*(a+1)**3*(3*a-1)),
                11:-1/(18*a*(a+1)**2),12:S.Rational(1,2),
                13:S.Rational(1,6),14:S.Rational(-1,30),15:S.Integer(1)}.items():relation[j]=v
    Lie_matrix=sum((relation[j]*G.F14.matrix_from_lie({j:F(1)}) for j in range(15) if relation[j]),S.zeros(5))
    K=Lie_matrix+S.eye(5)/30
    alpha,beta,gamma,delta,epsilon=relation[0],relation[1],relation[2],relation[10],relation[11]
    expected_K=S.Matrix([[S.Rational(1,2),alpha,0,0,gamma],[0,S.Rational(1,6),0,gamma,beta],
                         [0,0,S.Rational(1,6),delta,epsilon],[0,0,0,S.Rational(-1,2),0],
                         [0,0,0,-alpha,S.Rational(-1,6)]])
    assert (K-expected_K).applyfunc(S.cancel)==S.zeros(5)
    assert (K.T*G.omega_matrix()+G.omega_matrix()*K).applyfunc(S.cancel)==S.zeros(5)
    assert not columns[3]
    assert all(S.cancel(sum(relation[j]*columns[j].get(i,0) for j in range(16)))==0 for i in range(126))
    R=S.diag(s,s,1,1/s,1/s)
    moved=G.A.pullback(R,row,S.Integer(1))
    G.A.equal({i:S.cancel(s*s*v) for i,v in moved.items()},family(a,c/s))

    # The two-parameter family is exactly the nonpositive normal graph.
    _,_,_,_,normal_basis,_,full,_,_=B.exact_data()
    raw={i:S.cancel(row.get(i,0)-S.Rational(str(base.get(i,0)))) for i in set(row)|set(base)}
    fullco={}
    for i,v in raw.items():
        if not v:continue
        remainder,col=full.solve({i:F(1)})
        assert not remainder
        L.accumulate(fullco,col,v)
    fullco={i:S.factor(v) for i,v in fullco.items() if S.cancel(v)}
    assert not any(i<15 for i in fullco)
    normalco={i-15:v for i,v in fullco.items() if 15<=i<24}
    G.A.equal(normalco,{6:a,7:-2*a,8:c})

    # Rank four is checked directly at a chart point; q* containment is separate.
    point=(1,1,1,1,1)
    matrix=S.zeros(5)
    for (i,j),terms in zip(P.pairs,q):
        if i>=5 or j>=5:continue
        value=sum(S.Rational(str(v))*S.prod(S.Integer(point[k])**m[k] for k in range(5)) for m,v in terms.items())
        matrix[i,j]=value;matrix[j,i]=-value
    minor=None
    from itertools import combinations
    for inds in combinations(range(5),4):
        det=matrix.extract(inds,inds).det()
        if det:minor={'indices':list(inds),'determinant':str(det)};break
    assert minor is not None

    # Dominant constant evaluation from a single H orbit, on all ten entries.
    chart_variables=S.symbols('v0:5');chart_point=(1,2,3,4,5)
    substitute=dict(zip(chart_variables,chart_point));origin=dict.fromkeys(chart_variables,0)
    def chart_poly(terms):
        return sum((S.Rational(str(v))*S.prod(z**e for z,e in zip(chart_variables,m[:5]))
                    for m,v in terms.items()),S.Integer(0))
    chart_matrix=S.zeros(5)
    for (i,j),terms in zip(P.pairs,q):
        if i>=5 or j>=5:continue
        chart_matrix[i,j]=chart_poly(terms);chart_matrix[j,i]=-chart_matrix[i,j]
    linear_actions=[]
    assert CC.LINEAR_LIE_INDICES==[0,4,8,9,12,13,14]
    for i in CC.LINEAR_LIE_INDICES:
        field=S.Matrix([chart_poly(v) for v in lie[i][:5]])
        differential=field.jacobian(chart_variables)
        assert field.subs(origin)==S.zeros(5,1)
        assert all(not v.free_symbols for v in differential)
        linear_actions.append(differential)
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    upper=lambda matrix:S.Matrix([matrix[i,j] for i,j in pairs])
    value=chart_matrix.subs(substitute)
    linear_orbits=S.Matrix.hstack(*[upper(v*value+value*v.T) for v in linear_actions])
    evaluation=upper(chart_matrix).jacobian(chart_variables).subs(substitute)
    dominance=linear_orbits.row_join(evaluation);pivots=dominance.rref()[1]
    assert list(pivots)==[0,1,2,3,4,5,6,8,9,10]
    determinant=S.factor(dominance[:,list(pivots)].det())
    assert determinant==S.Rational(757256192,22143375)
    constant_report={'chart_point':list(chart_point),'linear_isotropy_Lie_indices':CC.LINEAR_LIE_INDICES,
                     'matrix_shape':[10,12],'full_matrix':O.G.matrix_encode(dominance),
                     'rank':10,'nonzero_minor_columns':list(pivots),'nonzero_minor':str(determinant),
                     'parameter_derivatives_used':False,'one_H_orbit_closure_contains_all_W0':True,
                     'ordinary_reduced_component_constant_intersection':'W0',
                     'proof':'lem:fivefold-constant-evaluation-dominance and ideal inclusion'}

    # Full Euler contractions b* -> p_a ~ p_o -> q*, not inclusion via C14.
    T=S.diag(1,s*s,1/s,1,1/(s*s))
    G.A.equal(G.A.pullback(T,G.symrow(base),1/s),
              {**G.symrow(O.AFFINE_POINT),115:s*s})
    go=S.eye(5);go[1,1],go[1,4],go[4,1],go[4,4]=1,S.Rational(1,2),-1,S.Rational(1,2)
    G.A.equal(G.A.pullback(go,G.symrow(O.OPEN_POINT),S.Integer(1)),G.symrow(O.AFFINE_POINT))
    grading=S.diag(s,s,s,1/s,1/s)
    qstar={103:S.Integer(-1),125:S.Integer(1)}
    contraction={i:S.expand(s**4*v) for i,v in G.A.pullback(grading,G.symrow(O.OPEN_POINT),s).items()}
    expected=dict(qstar);expected.update({48:-s*s,85:s*s,111:-s**4})
    G.A.equal(contraction,expected)

    # Scheme intersections of the selected formal branches in the same nine-normal slice.
    x=S.symbols('x0:9');t=x[7]
    negative=[*x[:6],2*x[6]+x[7]]
    Sp=[x[0],x[2],x[3],x[4],x[5],x[8],2*x[6]-x[7]]
    f=2*(4*t*t-t-2)/((t-1)*(t+2))
    k=(3*t+2)*(2*t**3-7*t*t-8*t-4)/((t-1)**2*(t+2)**3)
    fn,fd=S.fraction(S.factor(f));kn,kd=S.fraction(S.factor(k))
    Tor=[x[0],x[4],x[5],x[8],2*x[6]+x[7],fd*x[2]-fn*x[3],kd*x[1]-kn*x[3]**2]
    C1=[x[1]+x[0]**4/4,*x[2:]]
    C2=[x[1]+3*x[0]**4/16,x[2]-x[0]**2,x[3]-x[0]**2/2,*x[4:]]
    branch_intersections=[]
    for name,ideal,dimension in [('Sp1',Sp,13),('rho_torus',Tor,14),('C14_I',C1,13),('C14_II',C2,13)]:
        basis=list(S.groebner(negative+ideal,*x,order='lex',domain=S.QQ))
        expected=[*x[:6],x[6]+x[7]/2,x[8]] if name=='rho_torus' else list(x)
        assert basis==expected
        branch_intersections.append({'other_selected_branch':name,'normal_ideal_sum_groebner':list(map(str,basis)),
                                     'full_intersection_regular_dimension':dimension,
                                     'torus_intersection_is_orbit13_times_zero_fixed_line':name=='rho_torus'})

    # Read the current primary proof locations for the complete old15 census.
    old_families=[
      ('rho',1,[14,14],'Gm','fivefold-cubic-thickness.tex','thm:fivefold-cubic-thickness'),
      ('rho_positive_resonances',2,[15,15],'trivial','fivefold-rho-strata.tex','thm:fivefold-rho-resonant-completions'),
      ('rho_negative_regular',1,[15,15],'trivial','fivefold-rho-strata.tex','prop:fivefold-rho-negative-component'),
      ('rho_negative_square_zero',1,[15,15],'trivial','fivefold-negative-point.tex','thm:fivefold-negative-point'),
      ('zero_T',3,[13,14],'Gm2','fivefold-rho-zero-torus.tex','thm:fivefold-rho-zero-torus-global'),
      ('zero_Sp',2,[13,14],'Gm2','fivefold-zero-global.tex','thm:fivefold-zero-two-global'),
      ('L_V',2,[14,15],'Gm_or_Ga','fivefold-one-positive.tex','thm:fivefold-one-three-new-components'),
      ('E_F',2,[13,14],'Ga2','fivefold-ef-global.tex','thm:fivefold-EF-global-components'),
      ('Eprime',1,[13,14],'Ga2','fivefold-f-minus-component.tex','thm:fivefold-F-minus-new-component'),
      ('Lprime',1,[14,15],'Gm','fivefold-lprime-stabilizers.tex','prop:fivefold-Lprime-canonical-stabilizer'),
      ('Fplus',1,[13,14],'Ga2','fivefold-f-plus-local.tex','thm:fivefold-F-plus-new-component'),
      ('skew_T',8,[13,14],'Gm2','fivefold-skew-torus.tex','thm:fivefold-skew-torus-eight-components')]
    assert sum(r[1] for r in old_families)==25
    records=[];sources=[]
    for name,count,dims,group,filename,label in old_families:
        path=ROOT/'papers/sections'/filename
        assert '\\label{'+label+'}' in path.read_text()
        sources.append(path)
        records.append({'family':name,'number':count,'generic_G_H_orbits':dims,
                        'generic_connected_G_stabilizer':group,'proof':filename,'label':label})
    rho=json.loads((ROOT/'certificates/fivefold_cubic_thickness.json').read_text())
    assert rho['G_orbit_dimension']==rho['H_orbit_dimension']==14
    assert rho['generic_G_stabilizer_identity_component']=='Gm'
    dependencies=[Path(__file__),Path(G.__file__),Path(B.__file__),Path(CC.__file__),
                  ROOT/'certificates/fivefold_cubic_thickness.json']+sources
    return {'date':'2026-12-10','version':'0.53','field':'Q(a,c)',
       'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
       'component_name':'C15^(q,-)', 'family':G.A.encode(row),
       'denominator':str(den),'denominator_at_origin':-3,
       'entire_two_parameter_Jacobi_checked':True,
       'normal_graph':G.A.encode(normalco),'group_coordinates_zero':True,
       'R_action_c_to_c_over_s':True,'H_generators_on_c_equal_one':
          {'G_nilpotent_Lie_index':3,'second_H_relation':list(map(str,relation)),
           'all_126_Euler_identities_checked':True},
       'generic_G_H_orbit_dimensions':[14,14],
       'generic_connected_G_stabilizer':'Ga',
       'nilpotent_generator_matrix':O.G.matrix_encode(N),'generator_rank':1,'generator_square_zero':True,
       'sample_a_c':['2','1'],'sample':O.G.encode(sample),'sample_full_linear_data':linear,
       'sample_H_plus_parameter_rank':augmented,'sample_full_quadratic_cokernel':list(map(str,quadrics)),
       'sample_rank_four_chart_point':list(point),'sample_nonzero_four_minor':minor,
       'irreducible_H_saturation_dimension':15,
       'entire_component_uses_prior_full_local_dimension_15_at_bstar':True,
       'previous_15_component_census':records,'selected_formal_branch_intersections':branch_intersections,
       'distinct_from_all_previous_38_uses_orbits_and_nilpotent_vs_semisimple':True,
       'contains_b_star_p_affine_p_open_q_star':True,
       'b_star_to_p_affine_matrix':O.G.matrix_encode(T),
       'p_open_to_p_affine_matrix':O.G.matrix_encode(go),
       'qstar_contraction':G.A.encode(contraction),
       'full_global_component_exhaustion':False,
       'generic_full_completed_ring_or_multiplicity_determined':False,
       'whole_reduced_component_completion_at_bstar_determined':False,
       'constant_evaluation_dominance':constant_report,'Q000_containment_determined':True,
       'ordinary_constant_intersection_determined':True,'ordinary_constant_intersection':'W0',
       'formal_proof_assistant_used':False}


def main():
    p=ArgumentParser(description=__doc__);p.add_argument('--write',action='store_true');args=p.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: new15 Ga component, full Jacobi and generic orbit identities, separation from the previous38, b*/p_a/p_o/q* passage and exact W0 intersection.')

if __name__=='__main__':main()
