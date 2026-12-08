#!/usr/bin/env python3
"""Exact global equations of the two known reduced L/V positive components.

Reconstruct the entire 127-equation Q000 positive fibre once.  A polynomial
closed A4 graph and a polynomial finite parametrization of the Veronese
threefold cone times A1 both annihilate every equation.  Their coordinate
rings, the previously certified L/V points, their scheme intersection, and
the nonreduced x19=0 Cartier divisor on V are checked in exact arithmetic
over QQ, with the known V point evaluated over QQ(sqrt(7)).

Identification with D_L and D_V uses the previously proved unique regular
four-dimensional component germs.  This does not establish that these are
all components of P+, or that the full ambient scheme is reduced along them.
"""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_positive_model as M

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lv_components.json'
SOURCE = ROOT/'certificates/fivefold_component_directions.json'
Q = flint.fmpq


def L_embedding(ctx):
    z,u,v,t = ctx.gens()
    point = [ctx.constant(0)]*25
    values = {0:8*z-20*u-8*v+8*t, 1:2*u+v, 2:-2*u-v,
              3:-3*z+3*u+v, 5:z, 11:-3*u-v+3*t, 12:2*v,
              13:u, 15:v, 19:t, 22:-t*z+2*u*u+2*u*v}
    for i,value in values.items():
        point[i] = value
    return point


def V_embedding(ctx):
    A,B,C,k = ctx.gens()
    point = [ctx.constant(0)]*25
    values = {0:C*C-A*A+k-2*A*B-B*B, 1:2*A*B, 2:-2*A*B,
              3:B*C-Q(1,4)*k, 5:B*B, 11:A*C+Q(1,4)*k,
              12:k, 13:A*B-Q(1,4)*k, 15:Q(1,2)*k, 19:A*A,
              22:A*A*B*B-Q(1,8)*k*k}
    for i,value in values.items():
        point[i] = value
    return point


def symbolic_evaluate(poly, values):
    return S.expand(sum(S.Rational(str(coefficient))*
                        S.prod(x**n for x,n in zip(values, monomial))
                        for monomial,coefficient in poly.to_dict().items()))


def check_component(name, ctx, point, equations, values, source):
    assert len(point) == 25 and len(equations) == 127
    for i,equation in enumerate(equations):
        assert not equation.compose(*point), (name, i)
    sample = next(s for s in source['samples'] if s['component'] == name)
    known = [S.sympify(v)*4 for v in sample['x_coordinates']]
    known += [S.sympify(v)*16 for v in sample['y_coordinates']]
    assert all(S.expand(symbolic_evaluate(p, values)-q) == 0
               for p,q in zip(point, known))
    return {'component': 'D_L' if name == 'C15_1L' else 'D_V',
            'parameter_names': list(ctx.names()),
            'x_coordinates': list(map(str, point[:22])),
            'y_coordinates': list(map(str, point[22:])),
            'known_point_parameters': list(map(str, values)),
            'all_127_full_equations_vanish_as_polynomials_over_Q': True,
            'known_normalized_point_matched_exactly': True}


def cone_and_boundary():
    A,B,C,t,s,j,z,ell,n,k = S.symbols('A B C t s j z ell n k')
    variables = (t,s,j,z,ell,n)
    minors = [t*z-s*s, t*ell-s*j, t*n-j*j,
              s*ell-z*j, s*n-j*ell, z*n-ell*ell]
    parametrization = [t-A*A, s-A*B, j-A*C, z-B*B, ell-B*C, n-C*C]
    elimination = S.groebner(parametrization, A,B,C,*variables, order='lex')
    kernel = [g.as_expr() for g in elimination.polys
              if not g.as_expr().has(A,B,C)]
    kernel_basis = S.groebner(kernel, *variables, order='lex')
    minor_basis = S.groebner(minors, *variables, order='lex')
    assert all(minor_basis.reduce(g)[1] == 0 for g in kernel)
    assert all(kernel_basis.reduce(g)[1] == 0 for g in minors)
    assert len(kernel) == 6

    # Every nonvertex point is in one of the three smooth diagonal charts.
    chart_t = {z:s*s/t, ell:s*j/t, n:j*j/t}
    chart_z = {t:s*s/z, j:s*ell/z, n:ell*ell/z}
    chart_n = {t:j*j/n, s:j*ell/n, z:ell*ell/n}
    for chart in (chart_t,chart_z,chart_n):
        assert all(S.cancel(f.subs(chart, simultaneous=True)) == 0 for f in minors)
    assert all(S.expand(f.subs({t:0,z:0,n:0}, simultaneous=True)) in
               (-s*s,-s*j,-j*j,s*ell,j*ell,-j*ell,-ell*ell,0)
               for f in minors)
    jacobian = S.Matrix(minors).jacobian(variables)
    assert jacobian.subs(dict.fromkeys(variables, 0)) == S.zeros(6)

    boundary_basis = S.groebner(minors+[t], *variables, order='lex')
    radical_generators = [t,s,j,z*n-ell*ell]
    radical_basis = S.groebner(radical_generators, *variables, order='lex')
    assert all(radical_basis.reduce(f)[1] == 0 for f in minors+[t])
    assert all(boundary_basis.reduce(f)[1] == 0 for f in (s*s,s*j,j*j))
    # Modulo (t,s,j) the reduced boundary is zn=ell^2, an integral quadric.
    reduced_boundary = S.groebner(minors+[t,s,j], *variables, order='lex')
    assert all(reduced_boundary.reduce(f)[1] == 0 for f in radical_generators)
    assert all(radical_basis.reduce(g.as_expr())[1] == 0 for g in reduced_boundary.polys)
    assert chart_z[t] == s*s/z  # Generic local equation of the Cartier divisor.

    return {'rank_one_symmetric_matrix': [['t','s','j'],['s','z','ell'],['j','ell','n']],
            'defining_quadrics': list(map(str,minors)),
            'parametrization_kernel_equals_six_minors_by_exact_elimination': True,
            'image_ring': 'Q[A^2,A*B,A*C,B^2,B*C,C^2,k]',
            'sign_involution': '(A,B,C,k) -> (-A,-B,-C,k)',
            't_nonzero_coordinate_inverse': {str(a):str(b) for a,b in chart_t.items()},
            'three_diagonal_charts_checked': True,
            'singular_locus': 't=s=j=z=ell=n=0; k arbitrary',
            'singular_locus_component_tangent_dimension': 7,
            'boundary_Cartier_equation': 't=x19=0',
            'boundary_radical_generators': list(map(str,radical_generators)),
            'boundary_nilradical_generators_mod_t': ['s','j'],
            'boundary_nilradical_square_zero_products_checked': ['s^2','s*j','j^2'],
            'boundary_on_z_nonzero': {'t':'s^2/z','j':'s*ell/z','n':'ell^2/z'},
            'boundary_generic_multiplicity': 2,
            'reduced_boundary': 'Spec Q[z,ell,n,k]/(z*n-ell^2)'}


def intersection_and_union():
    t,s,j,z,ell,n,k,T = S.symbols('t s j z ell n k T')
    matrix = S.Matrix([[t,s,j],[s,z,ell],[j,ell,n]])
    minors = [t*z-s*s,t*ell-s*j,t*n-j*j,s*ell-z*j,s*n-j*ell,z*n-ell*ell]
    L = {j:3*(t-s),ell:3*(s-z),n:9*(t-2*s+z)}
    quadric = t*z-s*s
    multiples = [1,-3,9,-3,9,9]
    assert [S.expand(p.subs(L,simultaneous=True)) for p in minors] == [m*quadric for m in multiples]
    z0,u0,v0,t0 = S.symbols('z0 u0 v0 t0')
    from_L = {z:z0,s:u0+v0/2,t:t0,k:2*v0}
    yL = -t0*z0+2*u0*u0+2*u0*v0
    yV = s*s-k*k/8
    common_y = 2*s*s-t*z-k*k/8
    assert S.expand(common_y.subs(from_L,simultaneous=True)-yL) == 0
    assert S.expand(common_y-yV+quadric) == 0
    B = S.Matrix([[1,0],[0,1],[3,-3]])
    assert matrix.subs(L,simultaneous=True) == B*S.Matrix([[t,s],[s,z]])*B.T

    H_L = 1/(1-T)**4
    H_V = (1+3*T)/(1-T)**4
    H_intersection = (1-T*T)/(1-T)**4
    H_union = S.factor(H_L+H_V-H_intersection)
    assert S.cancel(H_union-(1+3*T+T*T)/(1-T)**4) == 0
    assert S.limit((1-T)**4*H_union,T,1) == 5
    assert S.series(H_union,T,0,2).removeO() == 1+7*T
    assert [S.diff(quadric,a) for a in (t,s,z,k)] == [z,-2*s,t,0]

    union_generators = [S.expand(minors[i]-multiples[i]*quadric) for i in range(1,6)]
    g2,g3,g4,g5,g6 = union_generators
    a1,a2,a3 = j-3*t+3*s,ell-3*s+3*z,n-9*t+18*s-9*z
    assert S.expand(quadric*a1-s*g2+t*g4) == 0
    assert S.expand(quadric*a2-z*g2+s*g4) == 0
    assert S.expand(quadric*a3-(ell-3*z)*g2-3*s*g4+s*g5-t*g6) == 0
    # If J=(g2,...,g6), then I_V=(quadric,J), J is contained in I_L,
    # and these identities give quadric*I_L subset J.  Since quadric is
    # a nonzero divisor modulo the linear prime I_L, I_L intersect I_V=J.

    # V is free over Q[t,z,n,k] with basis 1,s,j,ell; L is polynomial
    # over the same four parameters.  Together with the CM intersection,
    # the depth lemma makes the union CM.  These linear parameters are
    # therefore a regular sequence, so its Artinian reduction detects type.
    artinian = [S.expand(p.subs({t:0,z:0,n:0,k:0})) for p in union_generators]
    assert artinian == [-s*j-3*s*s,-j*j+9*s*s,s*ell-3*s*s,
                        -j*ell+9*s*s,-ell*ell+9*s*s]
    artinian_basis = S.groebner(artinian,j,ell,s,order='grevlex')
    assert artinian_basis.reduce(s*s)[1] != 0
    assert all(artinian_basis.reduce(S.prod(monomial))[1] == 0
               for monomial in combinations_with_replacement((s,j,ell),3))
    multiplication = S.Matrix([[1,-3,3],[-3,9,9],[3,9,9]])
    assert multiplication.det() == -324
    for i,left in enumerate((s,j,ell)):
        for h,right in enumerate((s,j,ell)):
            assert artinian_basis.reduce(left*right-multiplication[i,h]*s*s)[1] == 0

    # On t != 0 eliminate ell,n with g2,g3.  The remaining ideal is the
    # single ordinary crossing equation q*a, globally on this principal open.
    q,a = S.symbols('q a')
    node_j = a+3*(t-s)
    node_chart = {z:(q+s*s)/t, j:node_j,
                  ell:(s*node_j-3*q)/t, n:(node_j*node_j+9*q)/t}
    node_remainders = [S.Integer(0),S.Integer(0),-q*a/t,3*q*a/t,
                       q*a*(node_j+3*s+3*t)/t**2]
    assert all(S.cancel(g.subs(node_chart,simultaneous=True)-remainder) == 0
               for g,remainder in zip(union_generators,node_remainders))
    assert S.cancel(quadric.subs(node_chart,simultaneous=True)-q) == 0
    assert S.cancel((j-3*(t-s)).subs(node_chart,simultaneous=True)-a) == 0

    # Check that the common A7 graph indeed gives all 25 L/V coordinates.
    common_x = [S.Integer(0)]*22
    for i,value in {0:n-t+k-2*s-z,1:2*s,2:-2*s,3:ell-k/4,5:z,
                    11:j+k/4,12:k,13:s-k/4,15:k/2,19:t}.items():
        common_x[i] = value
    Lctx = flint.fmpq_mpoly_ctx.get(('z0','u0','v0','t0'))
    Lpoint = L_embedding(Lctx)
    for expression,polynomial in zip(common_x+[common_y,S.Integer(0),S.Integer(0)],Lpoint):
        actual = expression.subs(L,simultaneous=True).subs(from_L,simultaneous=True)
        expected = symbolic_evaluate(polynomial,(z0,u0,v0,t0))
        assert S.expand(actual-expected) == 0
    A,B,C,kk = S.symbols('A B C kk')
    from_V = {t:A*A,s:A*B,j:A*C,z:B*B,ell:B*C,n:C*C,k:kk}
    Vctx = flint.fmpq_mpoly_ctx.get(('A','B','C','kk'))
    Vpoint = V_embedding(Vctx)
    for expression,polynomial in zip(common_x+[common_y,S.Integer(0),S.Integer(0)],Vpoint):
        assert S.expand(expression.subs(from_V,simultaneous=True)-
                        symbolic_evaluate(polynomial,(A,B,C,kk))) == 0

    return {'common_linear_coordinates': ['t','s','j','z','ell','n','k'],
            'common_x_coordinates': list(map(str,common_x)),
            'common_y_coordinates': [str(common_y),'0','0'],
            'L_equations': ['j-3*(t-s)','ell-3*(s-z)','n-9*(t-2*s+z)'],
            'V_minors_restricted_to_L_are_quadric_times': multiples,
            'scheme_intersection_equation_in_L': str(quadric),
            'intersection_singular_locus': 't=s=z=0; k arbitrary',
            'intersection_Hilbert_series': str(H_intersection),
            'reduced_union_five_quadratic_generators': list(map(str,union_generators)),
            'L_ideal_times_quadric_in_union_generators_three_identities_checked': True,
            'union_Hilbert_series': str(H_union),
            'union_vertex_line_tangent_dimension': 7,
            'union_vertex_line_Hilbert_Samuel_multiplicity': 5,
            'union_Cohen_Macaulay_uses_depth_lemma_and_Veronese_free_basis': True,
            'Veronese_free_basis_over_Q_t_z_n_k': ['1','s','j','ell'],
            'Artinian_reduction_linear_parameters': ['k','t','z','n'],
            'Artinian_reduction_quadrics': list(map(str,artinian)),
            'Artinian_reduction_Hilbert_function': [1,3,1],
            'Artinian_reduction_multiplication_basis': ['s','j','ell'],
            'Artinian_reduction_multiplication_top_basis': 's^2',
            'Artinian_reduction_multiplication_matrix': [[int(a) for a in row] for row in multiplication.tolist()],
            'Artinian_reduction_multiplication_determinant': -324,
            'Artinian_reduction_socle_dimension': 1,
            'reduced_union_Gorenstein_uses_Cohen_Macaulay_regular_sequence': True,
            'x19_nonzero_union_model': 'A2_(s,k) times Gm_t times Spec Q[q,a]/(q*a)',
            'x19_nonzero_union_forward': {'q':'t*z-s^2','a':'j-3*(t-s)'},
            'x19_nonzero_union_inverse': {str(variable):str(expression) for variable,expression in node_chart.items()},
            'x19_nonzero_union_generator_remainders': list(map(str,node_remainders)),
            'x19_nonzero_union_inverse_and_ideal_checked': True,
            'x19_nonzero_union_L_equation': 'a=0',
            'x19_nonzero_union_V_equation': 'q=0',
            'nonvertex_intersection_completed_union': 'C[[r1,r2,r3,a,b]]/(a*b)',
            'completed_union_statement_uses_smooth_divisor_fiber_product_argument': True,
            'full_ambient_positive_fibre_local_type_not_claimed': True}


def compute():
    model,_,equations = M.reconstruct()
    assert model == json.loads(M.CERTIFICATE.read_text())
    source = json.loads(SOURCE.read_text())
    Lctx = flint.fmpq_mpoly_ctx.get(('z','u','v','t'))
    Lpoint = L_embedding(Lctx)
    assert [Lpoint[i] for i in (5,13,15,19)] == list(Lctx.gens())
    L = check_component('C15_1L',Lctx,Lpoint,equations,
                        list(map(S.Integer,(0,2,-6,1))),source)
    L.update({'closed_graph_inverse_coordinate_indices': [5,13,15,19],
              'reduced_component': 'A4',
              'x19_nonzero_locus': 'A3 times Gm',
              'x19_zero_Cartier_divisor': 'reduced A3'})

    Vctx = flint.fmpq_mpoly_ctx.get(('A','B','C','k'))
    A,B,C,k = Vctx.gens()
    Vpoint = V_embedding(Vctx)
    generators = [Vpoint[19],Q(1,2)*Vpoint[1],Vpoint[11]-Q(1,4)*Vpoint[12],
                  Vpoint[5],Vpoint[3]+Q(1,4)*Vpoint[12],
                  Vpoint[0]+Vpoint[19]-Vpoint[12]+Vpoint[1]+Vpoint[5],Vpoint[12]]
    assert generators == [A*A,A*B,A*C,B*B,B*C,C*C,k]
    assert all(p.compose(-A,-B,-C,k) == p for p in Vpoint)
    V = check_component('C15_1V',Vctx,Vpoint,equations,
                        [S.Integer(1),S.Integer(1),-8*S.sqrt(7)/7,S.Integer(8)],source)
    V.update({'invariant_coordinate_names': ['t','s','j','z','ell','n','k'],
              'invariant_coordinate_formulae': ['x19','x1/2','x11-x12/4','x5',
                                                'x3+x12/4','x0+x19-x12+x1+x5','x12'],
              'invariant_generators_recovered_from_x_coordinates': True,
              'reduced_component': '(A3/{+1,-1}) times A1',
              'x19_nonzero_locus': 'A3 times Gm'})
    cone = cone_and_boundary()
    intersection = intersection_and_union()
    return {'version':'v0.37','date':'2026-12-08',
            'full_positive_model_source':'fivefold_positive_model.json',
            'source_reconstructed_once_and_certificate_matched':True,
            'all_126_intrinsic_Euler_directions_in_source':True,
            'full_equations_by_weight':[3,49,64,11],
            'full_equation_count':len(equations),
            'known_point_source':'fivefold_component_directions.json',
            'component_identification_dependency':'thm:fivefold-LV-positive-regular; cor:fivefold-LV-positive-components',
            'components':[L,V],
            'V_cone_and_boundary':cone,
            'intersection_and_union':intersection,
            'exact_characteristic_zero_computation':True,
            'formal_proof_assistant_not_used':True,
            'full_positive_fibre_exhaustiveness_not_claimed':True,
            'ambient_scheme_reducedness_not_claimed':True}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: L/V component equations, all 127 identities, V boundary thickness, and Gorenstein reduced union.')
