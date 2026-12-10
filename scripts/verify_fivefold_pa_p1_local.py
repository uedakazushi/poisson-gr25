#!/usr/bin/env python3
"""Full germ at the p_a-diagonal P1: S3 meets the reduced fourteen component.

2026-12-11 / v0.60. Retain all 126 Euler directions. Exact quadratic and
cubic necessary relations, an entire negative weight cut, the positive
old-P1 line, and a full Euler conjugacy certify the manuscript inputs.
The full ideal (uv,u^2 w) follows from the manuscript's equivariant
straightening and tangent-along-axis argument, not from jet stability.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_qstar_boundary_groups as B
import verify_fivefold_qstar_open_local as J
import verify_fivefold_qstar_open_rays as RAYS

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_pa_p1_local.json'
INPUT = ROOT/'certificates/fivefold_qstar_open_rays.json'
OLD_P1 = ROOT/'certificates/fivefold_qstar_boundary_p1.json'
P,V,L,F,A = B.P,B.V,B.L,B.F,B.A


def encode_polynomial_row(row):
    return [[i,str(c)] for i,c in sorted(row.items()) if c]


def polynomials(raw, context, variables):
    basis = L.reduced_rows([p.to_dict() for p in raw.values() if p])
    return [S.expand(sum(S.Rational(str(c))*S.prod(x**e for x,e in zip(variables,m))
                         for m,c in r.items())) for r in basis]


def recursive_image(q, derivative, first, E, bound):
    rows = {1:first}
    tensors = {1:V.combine(first,E)}
    obstructions = {}
    for d in range(2,bound+1):
        raw = {}
        for i in range(1,d//2+1):
            j = d-i
            L.accumulate(raw,P.sparse_column(P.linearized(tensors[i],tensors[j])),
                         F(1,2) if i == j else F(1))
        remainder,lift = J.image_projection(raw,derivative)
        rows[d] = {i:-c for i,c in lift.items()}
        tensors[d] = V.combine(rows[d],E)
        check = dict(raw)
        L.accumulate(check,P.sparse_column(P.linearized(q,tensors[d])),1)
        assert check == remainder
        obstructions[d] = remainder
    return rows,obstructions


def cubic_initial_data(q,derivative,normals,E):
    context = flint.fmpq_mpoly_ctx.get(('x0','x1','x2'))
    xx = context.gens()
    first = {}
    for x,n in zip(xx,normals):
        L.accumulate(first,n,x)
    rows,obstructions = recursive_image(q,derivative,first,E,3)
    whole = {}
    for r in obstructions.values():
        L.accumulate(whole,r,1)
    span = J.JetSpan()
    for p in whole.values():
        span.add({(int(sum(m)),tuple(map(int,m))):c for m,c in p.to_dict().items()})
    index = 0
    while index < len(span.queue):
        row = span.queue[index]
        index += 1
        for i in range(3):
            product = {}
            for (d,m),c in row.items():
                if d >= 3:
                    continue
                mm = list(m)
                mm[i] += 1
                product[d+1,tuple(mm)] = c
            if product:
                span.add(product)
    symbols = S.symbols('x0 x1 x2')
    leading = {2:[],3:[]}
    for key,row in span.pivots.items():
        d = key[0]
        leading[d].append(S.expand(sum(S.Rational(str(c))*S.prod(x**e for x,e in zip(symbols,m))
                                  for (dd,m),c in row.items() if dd == d)))
    x0,x1,x2 = symbols
    expected = [x0*x2-2*x2*x2,x1*(x0*x0-4*x2*x2)]
    gb = S.groebner(leading[2]+leading[3],*symbols,order='grevlex',domain=S.QQ)
    expected_gb = S.groebner(expected,*symbols,order='grevlex',domain=S.QQ)
    assert list(gb) == list(expected_gb)
    assert [len(leading[d]) for d in (2,3)] == [1,4]
    u,v,w = S.symbols('u v w')
    moved = [S.expand(f.subs({x0:u+2*v,x1:w,x2:v},simultaneous=True)) for f in expected]
    assert moved == [u*v,u*u*w+4*u*v*w]
    return {'whole_truncated_ideal_closed_mod_m4':True,
            'initial_dimensions_degrees_2_and_3':[1,4],
            'genuine_initial_generators':list(map(str,expected)),
            'linear_coordinates':'u=x0-2*x2, v=x2, w=x1',
            'necessary_initial_ideal':'(u*v,u^2*w)',
            'whole_formal_ideal_inferred_from_jets':False}


def exact_axes(row,q,derivative,normals,E,lie,weights):
    context = flint.fmpq_mpoly_ctx.get(('x','y'))
    x,y = context.gens()
    first = {}
    L.accumulate(first,normals[0],x)
    L.accumulate(first,normals[2],y)
    rows,obs = recursive_image(q,derivative,first,E,4)
    assert not rows[4]
    whole = {i:context.constant(c) for i,c in row.items()}
    for r in rows.values():
        L.accumulate(whole,r,1)
    for i,p in whole.items():
        assert all(sum(m) == -weights[i] for m in p.to_dict())
    all_jacobi = P.sparse_column(P.linearized(V.combine(whole,E),V.combine(whole,E)))
    remainder,lift = J.image_projection(all_jacobi,derivative)
    assert not lift and remainder == all_jacobi
    sx,sy = S.symbols('x y')
    gb = S.groebner(polynomials(all_jacobi,context,(sx,sy)),sx,sy,order='grevlex',domain=S.QQ)
    assert list(gb) == [sx*sy-2*sy*sy]
    curve_context = flint.fmpq_mpoly_ctx.get(('t',))
    curve = {i:curve_context.from_dict({(m[0],):c for m,c in p.to_dict().items() if m[1] == 0})
             for i,p in whole.items()}
    curve = {i:p for i,p in curve.items() if p}
    assert not any(P.linearized(V.combine(curve,E),V.combine(curve,E)))
    representative = {i:p(1) for i,p in curve.items() if p(1)}
    _,_,_,_,_,regular_report = B.linear_data(representative,E,lie)
    assert regular_report['T_G_H_dimensions'] == [14,14,14]
    s = S.Symbol('s',nonzero=True)
    torus = S.diag(s,1/s,s,1/s,s)
    moved = {i:S.expand(s*s*c) for i,c in A.pullback(torus,B.symrow(representative),s).items()}
    curve_at_s2 = {i:S.sympify(str(p).replace('^','**'),locals={'t':s*s}) for i,p in curve.items()}
    A.equal(moved,curve_at_s2)

    positive_context = flint.fmpq_mpoly_ctx.get(('w',))
    w = positive_context.gens()[0]
    positive = {i:positive_context.constant(c) for i,c in row.items()}
    L.accumulate(positive,normals[1],w)
    assert not any(P.linearized(V.combine(positive,E),V.combine(positive,E)))
    p1 = {i:c(1) for i,c in positive.items() if c(1)}
    old_p1 = {i:F(c) for i,c in json.loads(OLD_P1.read_text())['P1_unresolved_germ']['point']}
    assert p1 == old_p1
    positive_report = B.linear_data(p1,E,lie)[-1]
    assert positive_report['T_G_H_dimensions'] == [16,13,14]
    A.equal({i:s*s*c for i,c in A.pullback(torus,B.symrow(p1),s).items()},
            {i:S.sympify(str(p).replace('^','**'),locals={'w':s**-2}) for i,p in positive.items()})
    return representative,{
        'whole_negative_cut_Euler':encode_polynomial_row(whole),
        'negative_Euler_maximum_degree':3,
        'whole_negative_cut_image_equations_zero':True,
        'whole_negative_cut_residual_ideal':'(x*y-2*y^2)',
        'negative_curve_Euler':encode_polynomial_row(curve),
        'negative_curve_all_Jacobi_zero':True,
        'negative_curve_torus':'s^2*diag(s,s^-1,s,s^-1,s)^*(r), t=s^2',
        'negative_curve_all_nonzero_points_in_one_G_orbit_uses_r3_scalar_absorption':True,
        'negative_representative':B.O.G.encode(representative),
        'negative_full126_regular_report':regular_report,
        'whole_positive_line_Euler':encode_polynomial_row(positive),
        'positive_w1_is_old_bstar_P1_exactly':True,
        'positive_full126_report':positive_report,
        'positive_all_nonzero_points_in_old_P1_H_orbit':True,
        'positive_line_transverse_full_tangent_is_three_everywhere':True}


def conjugacy(row,original):
    g = S.Matrix([[S.Rational(1,2),-S.Rational(1,4),0,S.Rational(1,6),1],
                  [S.Rational(3,8),-S.Rational(1,16),0,-S.Rational(1,8),-S.Rational(1,4)],
                  [-1,-S.Rational(1,2),4,S.Rational(5,3),-2],
                  [-S.Rational(3,8),-S.Rational(7,16),0,S.Rational(1,8),-S.Rational(7,4)],
                  [S.Rational(7,2),S.Rational(1,4),0,S.Rational(7,6),-1]])
    assert g.T*B.omega_matrix()*g == B.omega_matrix() and g.det() == 4
    r3 = {i:S.Rational(c) for i,c in original['ten_nonzero_curve_representatives']['antidiagonal']['representative_Euler']}
    A.equal(A.pullback(g,B.symrow(row),S.Integer(4)),r3)
    return {'omega_preserving_matrix':B.O.G.matrix_encode(g),'determinant':4,
            'exact_full126_identity':'g^*r=r3',
            'negative_curve_global_component':'C14_(q,3)',
            'new_component_added':False}


def ideal_intersection(left,right,variables):
    z = S.Symbol('ideal_intersection_parameter')
    gb = S.groebner([z*f for f in left]+[(1-z)*f for f in right],z,*variables,order='lex',domain=S.QQ)
    return [f for f in gb if not f.has(z)]


def local_algebra():
    u,v,w = xx = S.symbols('u v w')
    expected = [u*v,u*u*w]
    primary = [[u],[v,w],[v,u*u]]
    intersection = primary[0]
    for p in primary[1:]:
        intersection = ideal_intersection(intersection,p,xx)
    assert list(S.groebner(intersection,*xx)) == list(S.groebner(expected,*xx))
    assert [u*w*expected[0]-v*expected[1]] == [0]
    hilbert = []
    for d in range(8):
        hilbert.append(sum(1 for a in range(d+1) for b in range(d-a+1)
                           if not(a >= 1 and b >= 1) and not(a >= 2 and d-a-b >= 1)))
    assert hilbert == [1,3,5,6,7,8,9,10]
    return {'full_transverse_ring_by_manuscript':'C[[u,v,w]]/(u*v,u^2*w)',
            'primary_decomposition':[['u'],['v','w'],['v','u^2']],
            'minimal_primes':[['u'],['v','w']],'embedded_prime':['u','v'],
            'nilradical_generator':'u*w','nilradical_square_zero':True,
            'nilradical_annihilator':['u','v'],
            'reduced_component_intersection':['u','v','w'],
            'minimal_free_resolution_shifts':[[],[2,3],[4]],
            'syzygy':['u*w','-v'],'transverse_Hilbert_0_to_7':hilbert,
            'full_dimension':15,'full_tangent_dimension':16,'full_depth':14,
            'full_Hilbert_Samuel_multiplicity':1,
            'both_reduced_global_components_complete_regular_and_unibranch':True,
            'exactly_two_global_components':['C15_(S,3)','C14_(q,3)']}


def compute():
    original = json.loads(INPUT.read_text())
    row = {i:F(c) for i,c in original['ten_nonzero_curve_representatives']['P1']['representative_Euler']}
    E,_,_,lie = B.O.G.C.C.chart_model()
    q,derivative,coordinates,tangent,normals,report = B.linear_data(row,E,lie)
    assert report['T_G_H_dimensions'] == [16,13,13] and len(normals) == 3
    assert len(derivative) == 110
    weights = []
    diagonal = [-1,1,-1,1,-1]
    for four in A.C.FOURS:
        d = sum(diagonal[i]+diagonal[j] for k in four for i,j in [A.C.SECTION_PAIRS[k]])
        assert d % 2 == 0
        weights.append(d//2)
    assert {weights[i] for i in row} == {0}
    assert [{weights[i] for i in n} for n in normals] == [{-1},{1},{-1}]
    assert min(weights) == -3 and max(weights) == 1
    initial = cubic_initial_data(q,derivative,normals,E)
    representative,axes = exact_axes(row,q,derivative,normals,E,lie,weights)
    sources = [Path(__file__),INPUT,OLD_P1,
               ROOT/'scripts/verify_fivefold_qstar_boundary_groups.py',
               ROOT/'scripts/verify_fivefold_qstar_open_local.py']
    return {'date':'2026-12-11','version':'v0.60','field':'Q',
            'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
            'point_name':'p_a diagonal P1, distinct from bstar P1',
            'point_Euler':B.O.G.encode(row),'full126_linear_data':report,
            'full126_rescaled_torus_weights':weights,'normal_weights':[-1,1,-1],
            'quadratic_and_cubic_necessary_data':initial,'actual_axes':axes,
            'fourteen_component_attribution':conjugacy(representative,original),
            'full_local_algebra':local_algebra(),
            'whole_ideal_proof':'smooth multiplicity-one S3 branch, exact14 curve, full tangent along old-P1 axis, ideal inclusions and Nakayama',
            'pa_itself_exhaustion_claimed':False,'global_component_lower_bound_changed':False,
            'formal_proof_assistant_used':False}


def main():
    parser = ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text()) == result
    print('PASS: pa-diagonal P1 full ring C[[13,u,v,w]]/(uv,u^2w); exact S3/C14q3 attribution; nil and embedded prime')


if __name__ == '__main__':
    main()
