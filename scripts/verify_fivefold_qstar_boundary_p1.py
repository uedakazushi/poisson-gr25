#!/usr/bin/env python3
"""A new dimension-15 component with stabilizer torus ker(b*rho).

2026-12-10 / v0.53. The entire Euler family is Poisson, a full126 smooth
witness and the orbit-plus-family differential certify a genuine component,
and the manuscript separates its generic connected stabilizer from all
previous types. An exact constant contraction and the established capture
criterion put qstar on this component. P1 itself is retained as an unresolved
two-normal germ; no finite jet is used to assert its complete local ring.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_groups as B
import verify_fivefold_qstar_geometry as GEO
import verify_fivefold_qstar_capture as CAP

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_boundary_p1.json'
P,V,L,F,A = B.P,B.V,B.L,B.F,B.A
P1_SOURCE = ROOT/'certificates/fivefold_qstar_boundary_intersection.json'


def family(a,b,c):
    return {45:-a,52:a,75:1,77:b,82:a,93:a,95:c,97:(b+3*a)*(c+3*a)}


def component(E,lie):
    a,b,c = S.symbols('alpha beta gamma')
    row = family(a,b,c)
    tensor = V.combine(row,E)
    assert all(S.expand(v)==0 for pp in P.linearized(tensor,tensor) for v in pp.values())
    s,t = S.symbols('s t',nonzero=True)
    torus = S.diag(s,1/t,t,1/s,t)
    assert torus.T*B.omega_matrix()*torus == B.omega_matrix()
    assert S.cancel(torus.det()-t)==0
    A.equal(A.pullback(torus,row,t),row)
    reports=[]
    for values in [(1,0,0),(1,2,3)]:
        substitution = dict(zip((a,b,c),values))
        sample = B.ratrow({i:S.sympify(v).subs(substitution) for i,v in row.items()})
        q,derivative,coordinates,tangent,normals,report=B.linear_data(sample,E,lie)
        assert report['T_G_H_dimensions']==[15,13,14]
        assert report['G_Lie_kernel']==[[[12,'1']],[[13,'5'],[14,'1']]]
        directions=[V.combine(B.ratrow({i:S.diff(v,x).subs(substitution)
                    for i,v in row.items() if isinstance(v,S.Basic)}),E) for x in (a,b,c)]
        _,certificate=B.O.compact_rank([P.sparse_column(P.lie_derivative(f,q)) for f in lie]+
                                     [P.sparse_column(q)]+[P.sparse_column(v) for v in directions])
        assert certificate['rank']==15
        report.update({'parameters':list(values),'Euler':B.O.G.encode(sample),
                       'full_H_plus_actual_family':certificate})
        reports.append(report)
    # Equality of the radical character with a horizontal character is invariant
    # under projective scalar twist and conjugacy. The old rank-two torus types
    # have no such equality; signed permutation of the horizontal characters
    # does not change this criterion.
    radical_equals_horizontal=[(-1,0,1),(1,0,1),(0,-1,1),(0,1,1)]
    old_normals={'Sp':(0,0,1),'rho_zero_T':(1,1,2),'T_star':(1,2,-1)}
    def parallel(v,w):
        return S.Matrix.hstack(S.Matrix(v),S.Matrix(w)).rank()==1
    assert any(parallel((0,1,1),v) for v in radical_equals_horizontal)
    assert all(not any(parallel(n,v) for v in radical_equals_horizontal) for n in old_normals.values())
    return {'family_Euler':A.encode(row),'all_parameter_Jacobi_identity':True,
        'stabilizing_torus':B.O.G.matrix_encode(torus),'cover_kernel_character':[0,1,1],
        'generic_G_and_H_connected_stabilizer':'S=ker(b*rho), a two-dimensional torus',
        'all_parameter_torus_fixed_verified':True,'smooth_witnesses':reports,
        'full_component_dimension':15,'generic_reduced_and_smooth':True,
        'component_uses_actual_family_and_full_tangent_proof':True,
        'generic_stabilizer_uses_whole_family_fixedness_and_open_rank':True,
        'radical_character_also_occurs_in_horizontal_quotient':True,
        'previous_rank_two_torus_kernel_normals':{k:list(v) for k,v in old_normals.items()},
        'old_rank_two_tori_fail_the_character_equality':True,
        'separation_from_other_known15_components_uses_generic_dimension_and_torus_rank':True,
        'separation_from_new_additive15_component_uses_unipotent_versus_torus':True,
        'full_finite_stabilizer_classification_claimed':False}


def capture(E):
    chart=S.symbols('a b c d e')
    eps=S.Symbol('epsilon')
    source=B.ratrow(family(S.Integer(1),S.Integer(0),S.Integer(0)))
    tensor=V.combine(source,E)
    matrix=GEO.chart_matrix(tensor,chart)
    point=[0,1,0,1,0]
    value=matrix.subs(dict(zip(chart,point)))
    delta,kappa,_=CAP.invariants(value)
    incidence=CAP.C.incidence(value)
    assert (delta,kappa)==(9,108)
    assert incidence[2,:]==S.zeros(1,3)
    assert all(v==0 for v in CAP.C8_equations(incidence))
    assert value.rank()==4 and value.extract([0,1,3,4],[0,1,3,4]).det()==144
    contracted=matrix.subs({x:p+eps*x for x,p in zip(chart,point)},simultaneous=True).applyfunc(S.expand)
    coordinates=L.Span()
    for i,e in enumerate(E):coordinates.add(P.sparse_column(e),i)
    path={}
    maximum=max(S.degree(c,eps) for c in contracted if c)
    for degree in range(int(maximum)+1):
        sparse=[{} for _ in P.pairs]
        for j,(i,k) in enumerate(P.pairs):
            if k<5:
                polynomial=S.Poly(contracted[i,k].coeff(eps,degree),*chart,domain=S.QQ)
                sparse[j]={tuple(m)+(0,):F(str(c)) for m,c in polynomial.terms() if c}
        remainder,row=coordinates.solve(P.sparse_column(sparse))
        assert not remainder
        for i,c in row.items():path[i]=path.get(i,0)+S.Rational(str(c))*eps**degree
    assert GEO.chart_matrix(V.combine(path,E),chart)==contracted
    ctx=flint.fmpq_mpoly_ctx.get(('epsilon',))
    polynomial_row={i:ctx.from_dict({m:F(str(c)) for m,c in S.Poly(v,eps).terms()}) for i,v in path.items()}
    q=V.combine(polynomial_row,E)
    assert not any(P.linearized(q,q))
    return {'source_Euler':B.O.G.encode(source),'evaluation_point':point,
        'evaluated_constant_matrix':GEO.encode_matrix(value),
        'rank_four_minor_indices':[0,1,3,4],'rank_four_minor':144,
        'capture_incidence_matrix':GEO.encode_matrix(incidence),
        'common_quadratic_root':[0,1],'Delta':9,'K':108,
        'all_capture_C8_equations_zero':True,
        'entire_constant_contraction_Euler':A.encode(path),
        'entire_contraction_Jacobi_checked':True,
        'constant_contraction_uses_translation_uniform_scaling_and_Poisson_scalar':True,
        'qstar_containment_uses_theorem':'thm:fivefold-qstar-full-constant-capture',
        'qstar_on_new_component':True,'generic_Poisson_rank':4,
        'ordinary_constant_intersection_determined':False,
        'Q000_or_whole_W0_containment_claimed':False}


def constant_lower_bound(E,lie):
    # This is a differential lower bound, not an assertion that the generic
    # evaluation rank is exactly nine or that its image is a known hypersurface.
    chart=S.symbols('a b c d e')
    source=B.ratrow(family(1,0,0))
    matrix=GEO.chart_matrix(V.combine(source,E),chart)
    point=[2,3,5,7,11]
    substitution=dict(zip(chart,point))
    value=matrix.subs(substitution)
    indices=CAP.C.K.LINEAR_LIE_INDICES
    polynomial=lambda pp:sum(S.Rational(str(c))*S.prod(x**n for x,n in zip(chart,m[:5]))
                             for m,c in pp.items())
    linear=[S.Matrix([polynomial(pp) for pp in lie[i][:5]]).jacobian(chart) for i in indices]
    assert all(not any(v.free_symbols for v in M) for M in linear)
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    upper=lambda M:S.Matrix([M[i,j] for i,j in pairs])
    differential=S.Matrix.hstack(*[upper(M*value+value*M.T) for M in linear],
                                 upper(matrix).jacobian(chart).subs(substitution))
    columns=list(differential.rref()[1])
    rows=list(differential[:,columns].T.rref()[1])
    determinant=differential.extract(rows,columns).det()
    assert len(columns)==len(rows)==9 and determinant==-249599508480000
    incidence_determinant=CAP.C.incidence(value).det()
    assert incidence_determinant==13720
    return {'source_parameters':[1,0,0],'chart_point':point,
        'evaluated_constant_matrix':GEO.encode_matrix(value),
        'linear_Lie_indices':indices,'differential_column_order':'seven L directions then five chart directions',
        'full_differential_matrix':GEO.encode_matrix(differential),'witness_rank':9,
        'minor_rows':rows,'minor_columns':columns,'nonzero_minor':str(determinant),
        'capture_incidence_determinant':str(incidence_determinant),
        'Astar_upper_bound_disproved':True,'constant_intersection_dimension_bounds':[9,10],
        'constant_intersection_integral_uses':'lem:fivefold-constant-intersection-grading',
        'generic_evaluation_rank_exactly_nine_claimed':False,
        'exact_intersection_Q000_or_W0_claimed':False}


def p1_partial(E,lie):
    old=json.loads(P1_SOURCE.read_text())['all_nonzero_curve_representatives']['P1']
    row={i:F(c) for i,c in old['Euler']}
    q,derivative,coordinates,tangent,normals,report=B.linear_data(row,E,lie)
    assert report['T_G_H_dimensions']==[16,13,14] and len(normals)==2
    nt=[V.combine(n,E) for n in normals]
    obstruction={}
    for i,j in combinations_with_replacement(range(2),2):
        remainder,_=derivative.solve(P.sparse_column(P.linearized(nt[i],nt[j])))
        for key,c in remainder.items():obstruction.setdefault(key,{})[i,j]=c*(F(1,2) if i==j else F(1))
    basis=L.reduced_rows(list(obstruction.values()))
    x,y=S.symbols('x y')
    quadrics=[S.expand(sum(S.Rational(str(c))*(x,y)[i]*(x,y)[j] for (i,j),c in r.items())) for r in basis]
    assert quadrics==[9*x*x-49*y*y,3*x*y+7*y*y]
    direction=dict(normals[0]);L.accumulate(direction,normals[1],F(-3,7))
    w=V.combine(direction,E)
    remainder,lift=derivative.solve({k:c/2 for k,c in P.sparse_column(P.linearized(w,w)).items()})
    assert not remainder
    correction={i:-c for i,c in lift.items()}
    remainder,_=derivative.solve(P.sparse_column(P.linearized(w,V.combine(correction,E))))
    gradient,_=derivative.solve(P.sparse_column(P.linearized(w,nt[1])))
    assert remainder
    L.accumulate(remainder,gradient,F(-222,343))
    assert not remainder
    report.update({'point':B.O.G.encode(row),'complete_quadratic_obstruction_generators':list(map(str,quadrics)),
        'quadratic_ideal':'(3*x+7*y)*(x,y)','reduced_tangent_direction':B.O.G.encode(direction),
        'required_transverse_normal_coefficient_at_order_two':'-222/343',
        'image_correction_alone_has_nonzero_cubic_obstruction':True,
        'full_local_ring_or_membership_in_new_component_claimed':False})
    return report


def compute():
    E,_,_,lie=B.O.G.C.C.chart_model()
    result=component(E,lie)
    captured=capture(E)
    constants=constant_lower_bound(E,lie)
    partial=p1_partial(E,lie)
    dependencies=[Path(__file__),Path(B.__file__),Path(GEO.__file__),Path(CAP.__file__),P1_SOURCE]
    return {'date':'2026-12-10','version':'v0.53','field':'Q and rational function fields',
        'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'new_component':result,'constant_capture':captured,'constant_intersection_lower_bound':constants,
        'P1_unresolved_germ':partial,
        'finite_jet_extrapolation_used':False,'formal_proof_assistant_used':False}


def main():
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();report=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    else:assert report==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: new ker(b*rho) component, full smooth witnesses, generic stabilizer separation and qstar capture; P1 remains unresolved.')


if __name__=='__main__':main()
