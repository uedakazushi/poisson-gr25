#!/usr/bin/env python3
"""A dense common L/V boundary orbit and its complete intrinsic ordinary node.

Reconstruct the selected intersection point and the derivatives of two actual
component curves.  All 126 intrinsic Jacobi directions and all 15 group
directions are retained.  The two curve tangents, modulo the 14-dimensional
orbit, have a nonzero mixed obstruction and zero pure obstructions.  Exact
normalization gives a nine-term representative, whose entire stabilizer is
checked in the full normalizer of its two-dimensional stabilizer Lie algebra.

The full completed local ring and the dense-orbit conclusion use the formal
containment and dimension arguments in the manuscript, not a finite-jet guess.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_cubic_obstructions as C
import verify_fivefold_lv_components as B
import verify_fivefold_rho_stabilizers as A
import verify_fivefold_kernel_boundary as K

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lv_orbit_boundary.json'
P,V,L,Q = C.P,C.V,C.L,flint.fmpq


def encode(row):
    return [[int(i),str(c)] for i,c in sorted(row.items()) if c]


def matrix_encode(matrix):
    return [[str(c) for c in row] for row in matrix.tolist()]


def reconstruct_with_derivative(point,direction,E,weights,base,derivative,N1,N2):
    """Differentiate the exact triangular image elimination, with no truncation."""
    zero = [{} for _ in P.pairs]
    pieces,dpieces = {0:base},{0:zero}
    for weight in range(1,5):
        value,dvalue = zero,zero
        for scalar,dscalar,row in zip(point,direction,N1+N2):
            if C.C.C.degree(row,weights) == weight:
                tensor = V.combine(row,E)
                value = P.badd(value,tensor,scalar)
                dvalue = P.badd(dvalue,tensor,dscalar)
        obstruction = P.linearized(base,value)
        dobstruction = P.linearized(base,dvalue)
        for j in range(1,weight):
            obstruction = P.badd(obstruction,P.linearized(pieces[j],pieces[weight-j]),Q(1,2))
            dobstruction = P.badd(dobstruction,P.linearized(dpieces[j],pieces[weight-j]),Q(1,2))
            dobstruction = P.badd(dobstruction,P.linearized(pieces[j],dpieces[weight-j]),Q(1,2))
        remainder,lift = derivative.solve(P.sparse_column(obstruction))
        dremainder,dlift = derivative.solve(P.sparse_column(dobstruction))
        assert not remainder and not dremainder
        pieces[weight] = P.badd(value,V.combine(lift,E),-1)
        dpieces[weight] = P.badd(dvalue,V.combine(dlift,E),-1)
    total,dtotal = zero,zero
    for value,dvalue in zip(pieces.values(),dpieces.values()):
        total = P.badd(total,value)
        dtotal = P.badd(dtotal,dvalue)
    return total,dtotal


def lie_matrix(relation):
    matrices = V.POSITIVE_ROOTS+[{(j,i):v for (i,j),v in m.items()} for m in V.POSITIVE_ROOTS]
    matrices += [{(2,j):1} for j in (0,1,3,4)]
    matrices += [{(i,i):v for i,v in enumerate(d)} for d in V.DIAGONALS]
    result = S.zeros(5)
    for i,c in relation.items():
        if i == 15:
            continue
        for (j,k),v in matrices[i].items():
            result[j,k] += S.Rational(str(c))*v
    return result


def canonical_and_full_stabilizer(row,N,T):
    change = S.Matrix([
        [4,S.Rational(1,7),0,-S.Rational(7,96),S.Rational(1,24)],
        [8,S.Rational(26,7),0,-S.Rational(5,48),-S.Rational(1,12)],
        [8,S.Rational(50,7),1,-S.Rational(25,112),S.Rational(1,4)],
        [2,-S.Rational(83,14),0,S.Rational(31,192),-S.Rational(13,48)],
        [1,S.Rational(97,28),0,S.Rational(5,384),S.Rational(13,96)]])
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    assert change.T*omega*change == omega and change.det() == 1
    Nc = S.zeros(5)
    Nc[0,1],Nc[4,3] = 1,-1
    Tc = S.diag(1,0,0,-1,0)
    assert change.inv()*N*change == Nc and change.inv()*T*change == Tc
    source = {i:S.Rational(str(c)) for i,c in row.items()}
    canonical = {44:S.Integer(3),55:-S.Rational(7,384),86:S.Rational(7,384),
                 88:-S.Rational(7,384),92:S.Integer(3),99:-S.Rational(7,384),
                 103:-S.Rational(1,6),112:S.Integer(6),119:S.Rational(7,384)}
    A.equal(A.pullback(change,source,S.Integer(1)),canonical)

    a,d,rho = S.symbols('a d rho',nonzero=True)
    x,z = S.symbols('x z')
    kappa = S.Symbol('kappa',nonzero=True)
    normalizer = S.Matrix([[a,0,0,0,0],[0,d,0,0,0],[0,x,rho,0,0],
                           [0,0,0,1/a,0],[0,z,0,0,1/d]])
    assert normalizer.T*omega*normalizer == omega
    assert normalizer*Tc == Tc*normalizer
    assert normalizer*Nc == a/d*Nc*normalizer
    out = A.pullback(normalizer,canonical,rho)
    assert S.cancel(out[49]-7*z/(384*a)) == 0
    assert S.cancel(out[83]-7*x/(192*a*d*rho)) == 0
    assert S.cancel(out[55]+7/(384*a*d)) == 0
    assert S.cancel(out[103]+1/(6*a*d*rho*rho)) == 0
    assert S.cancel(out[44]-3*d/a+7*z/(192*a)) == 0
    equations = {i:S.factor(canonical.get(i,0)*kappa-out.get(i,0))
                 for i in set(canonical)|set(out)}
    for dd in (S.Integer(1),-S.Integer(1)):
        for rr in (S.Integer(1),-S.Integer(1)):
            A.equal({i:S.factor(v.subs({d:dd,rho:rr,x:0,z:0},simultaneous=True))
                     for i,v in out.items()}, {i:dd/a*v for i,v in canonical.items()})

    tau,u = S.symbols('tau u',nonzero=True)
    unipotent = S.eye(5)+tau*Nc
    torus = S.diag(u,1,1,1/u,1)
    central = S.diag(-1,-1,1,-1,-1)
    assert unipotent.T*omega*unipotent == omega
    assert torus.T*omega*torus == central.T*omega*central == omega
    A.equal(A.pullback(unipotent,canonical,S.Integer(1)),canonical)
    A.equal(A.pullback(torus,canonical,S.Integer(1)),{i:v/u for i,v in canonical.items()})
    A.equal(A.pullback(central,canonical,S.Integer(1)),canonical)
    assert torus*Nc*torus.inv() == u*Nc
    assert central*Nc == Nc*central and central*torus == torus*central
    assert central**2 == S.eye(5) and central != S.eye(5) and central != -S.eye(5)
    return {
        'symplectic_change_of_basis':matrix_encode(change),
        'canonical_Euler_coordinates':A.encode(canonical),
        'change_checked_in_all_126_Euler_coefficients':True,
        'canonical_nilpotent_N':matrix_encode(Nc),
        'canonical_semisimple_T':matrix_encode(Tc),
        'full_normalizer_after_Ga_adjustment':matrix_encode(normalizer),
        'all_normalizer_Euler_equations':[[i,str(v)] for i,v in sorted(equations.items()) if v],
        'necessary_and_sufficient_conditions':['x=z=0','d^2=rho^2=1','pullback multiplier=d/a'],
        'all_four_sign_solutions_checked_in_all_Euler_coefficients':True,
        'projective_identification':'simultaneous minus identity; normalize rho=1',
        'G_full_stabilizer':'Ga times mu2',
        'H_full_stabilizer':'(Ga semidirect Gm_weight_1) times mu2',
        'generators':{'unipotent':matrix_encode(unipotent),
                      'torus':matrix_encode(torus),'central_mu2':matrix_encode(central)},
        'H_scalar_on_generators':['1','u','1'],
        'generator_actions_and_group_relations_exactly_checked':True,
        'normalizer_exhaustiveness_uses_derived_Lie_line_and_fixed_scalar_coordinate':True,
    }


def additional_graph_samples(E,weights,base,D0,N1,N2,coordinates,lie):
    """Limited numerical evidence for other supports; no global orbit identification."""
    entries = [
        ('E_exact_sample_1',('4','1','-3','3','2','5','4'),(15,13,13,8,22)),
        ('F_exact_sample_1',('3','1','-1','3','1','17/3','4'),(15,13,13,8,22)),
        ('F_exact_sample_2',('1','0','0','1','0','3','0'),(15,13,13,8,22)),
        ('E_exact_sample_2',('-1','0','1','1','1','0','0'),(17,12,12,7,21)),
        ('F_exact_sample_3',('1','0','-1','1','1','2','0'),(20,11,11,7,20)),
        ('E_exact_sample_3',('0','1','1','3','2','1','4'),(18,13,13,8,22)),
    ]
    names = S.symbols('t s j z ell n k')
    source = json.loads(B.CERTIFICATE.read_text())['intersection_and_union']
    expressions = [S.sympify(value) for value in
                   source['common_x_coordinates']+source['common_y_coordinates']]
    constant_keys = [(i,P.Z) for i,(a,b) in enumerate(P.pairs) if b < 5]
    def evaluation(tensor):
        column = P.sparse_column(tensor)
        return {j:column.get(key,Q(0)) for j,key in enumerate(constant_keys)
                if column.get(key,Q(0))}
    reports = []
    for name,values,expected in entries:
        substitution = dict(zip(names,map(S.Rational,values)))
        point = [Q(str(expression.subs(substitution))) for expression in expressions]
        tensor,_ = reconstruct_with_derivative(point,[Q(0)]*25,E,weights,base,D0,N1,N2)
        assert not any(P.linearized(tensor,tensor))
        remainder,row = coordinates.solve(P.sparse_column(tensor))
        assert not remainder
        jacobi,orbit,orbit_evaluation = L.Span(),L.Span(),L.Span()
        for i,e in enumerate(E):
            jacobi.add(P.sparse_column(P.linearized(tensor,e)),i)
        for i,field in enumerate(lie):
            tangent = P.lie_derivative(field,tensor)
            orbit.add(P.sparse_column(tangent),i)
            orbit_evaluation.add(evaluation(tangent),i)
        gdim,Grelations = len(orbit),list(orbit.relations)
        orbit.add(P.sparse_column(tensor),15)
        orbit_evaluation.add(evaluation(tensor),15)
        full_evaluation = L.Span()
        for i,relation in enumerate(jacobi.relations):
            full_evaluation.add(evaluation(V.combine(relation,E)),i)
        flattening = K.flattening(row)
        assert (126-len(jacobi),gdim,len(orbit),len(orbit_evaluation),flattening['rank']) == expected
        report = {
            'label':name,'common_t_s_j_z_ell_n_k':list(values),
            'full_Euler_coordinates':encode(row),
            'all_intrinsic_Jacobi_coefficients_zero':True,
            'full_intrinsic_tangent_dimension':126-len(jacobi),
            'G_orbit_dimension':gdim,'H_orbit_dimension':len(orbit),
            'H_orbit_constant_evaluation_rank':len(orbit_evaluation),
            'full_tangent_constant_evaluation_rank':len(full_evaluation),
            'positive_tangent_dimension_from_full_evaluation_and_Ga3':126-len(jacobi)-len(full_evaluation)-3,
            'Euler_flattening':flattening,
            'G_stabilizer_Lie_relations':[encode(relation) for relation in Grelations],
            'H_stabilizer_Lie_relations':[encode(relation) for relation in orbit.relations],
            'global_component_identification_not_claimed':True,
            'generic_orbit_classification_not_claimed':True,
        }
        if name in ('E_exact_sample_1','F_exact_sample_1','F_exact_sample_2'):
            generators = [lie_matrix(relation) for relation in Grelations]
            semisimple = lie_matrix(orbit.relations[-1])
            assert len(generators) == 2
            assert all(N*N == S.zeros(5) for N in generators)
            assert generators[0]*generators[1] == generators[1]*generators[0] == S.zeros(5)
            assert all(semisimple*N-N*semisimple == N for N in generators)
            assert (5*semisimple-2*S.eye(5))*(5*semisimple+3*S.eye(5)) == S.zeros(5)
            assert semisimple.eigenvals() == {S.Rational(2,5):3,-S.Rational(3,5):2}
            report.update({
                'two_nilpotent_G_generators':[matrix_encode(N) for N in generators],
                'nilpotent_generator_ranks':[int(N.rank()) for N in generators],
                'all_pairwise_products_of_G_generators_zero':True,
                'H_semisimple_generator_trace_zero_projective_lift':matrix_encode(semisimple),
                'H_semisimple_eigenvalues_with_multiplicities':[['2/5',3],['-3/5',2]],
                'semisimple_commutator_with_each_nilpotent':'[S,N_i]=N_i',
                'finite_stabilizer_not_computed_for_this_extra_sample':True,
            })
        reports.append(report)
    return reports


def compute():
    E,weights,bases,D0,N1,N2 = C.local_basis()
    _,_,_,lie = C.C.chart_model()
    coordinates = L.Span()
    for i,e in enumerate(E):
        coordinates.add(P.sparse_column(e),i)
    def euler(tensor):
        remainder,row = coordinates.solve(P.sparse_column(tensor))
        assert not remainder
        return row

    Lctx = flint.fmpq_mpoly_ctx.get(('z','u','v','t'))
    Vctx = flint.fmpq_mpoly_ctx.get(('A','B','C','k'))
    Lgraph,Vgraph = B.L_embedding(Lctx),B.V_embedding(Vctx)
    Lvalues = [Q(4),Q(7,4),Q(1,2),Q(1)]
    Vvalues = [Q(1),Q(2),Q(-3),Q(1)]
    point = [poly(*Lvalues) for poly in Lgraph]
    assert point == [poly(*Vvalues) for poly in Vgraph]
    dL = [poly.derivative(0)(*Lvalues) for poly in Lgraph]
    dV = [poly.derivative(2)(*Vvalues) for poly in Vgraph]
    assert {i:c for i,c in enumerate(dL) if c} == {0:8,3:-3,5:1,22:-1}
    assert {i:c for i,c in enumerate(dV) if c} == {0:-6,3:2,11:1}
    p,tL = reconstruct_with_derivative(point,dL,E,weights,bases[0],D0,N1,N2)
    other,tV = reconstruct_with_derivative(point,dV,E,weights,bases[0],D0,N1,N2)
    assert p == other and not any(P.linearized(p,p))
    assert not any(P.linearized(p,tL)) and not any(P.linearized(p,tV))
    D = L.Span()
    for i,e in enumerate(E):
        D.add(P.sparse_column(P.linearized(p,e)),i)
    orbit,orows,otensors = L.Span(),[],[]
    for i,field in enumerate(lie):
        tensor = P.lie_derivative(field,p)
        row = euler(tensor)
        orows.append(row)
        otensors.append(tensor)
        orbit.add(row,i)
    gdim,Grelations = len(orbit),list(orbit.relations)
    orbit.add(euler(p),15)
    orows.append(euler(p))
    otensors.append(p)
    hdim,Hrelations,selected = len(orbit),list(orbit.relations),list(orbit.selected)
    tangent_L,tangent_V,full = L.Span(),L.Span(),L.Span()
    for i,row in enumerate(orows):
        tangent_L.add(row,i)
        tangent_V.add(row,i)
        full.add(row,i)
    tangent_L.add(euler(tL),16)
    tangent_V.add(euler(tV),16)
    full.add(euler(tL),16)
    full.add(euler(tV),17)
    mixed,_ = D.solve(P.sparse_column(P.linearized(tL,tV)))
    pure_L,_ = D.solve(P.sparse_column(P.linearized(tL,tL)))
    pure_V,_ = D.solve(P.sparse_column(P.linearized(tV,tV)))
    assert mixed and not pure_L and not pure_V
    tangents = [otensors[i] for i in selected]+[tL,tV]
    quadratic_classes = L.Span()
    for i in range(len(tangents)):
        for j in range(i,len(tangents)):
            remainder,_ = D.solve(P.sparse_column(P.linearized(tangents[i],tangents[j])))
            quadratic_classes.add(remainder,100*i+j)
    assert (126-len(D),gdim,hdim,len(tangent_L),len(tangent_V),len(full),len(quadratic_classes)) == (16,14,14,15,15,16,1)
    witness = (7,(1,1,0,0,0,0))
    assert mixed[witness] == -28 and P.triples[7] == (0,3,4)
    evaluation = L.Span()
    constant_keys = [(i,P.Z) for i,(a,b) in enumerate(P.pairs) if b < 5]
    for i,tensor in enumerate(otensors):
        column = P.sparse_column(tensor)
        evaluation.add({j:column.get(key,Q(0)) for j,key in enumerate(constant_keys)
                        if column.get(key,Q(0))},i)
    assert len(evaluation) == 8
    N,T = lie_matrix(Grelations[0]),lie_matrix(Hrelations[-1])
    assert N*N == S.zeros(5) and N.rank() == 2
    assert T**3 == T and T.rank() == 2 and T*N-N*T == N
    assert Hrelations[-1][15] == 1
    stabilizer = canonical_and_full_stabilizer(euler(p),N,T)
    extra = additional_graph_samples(E,weights,bases[0],D0,N1,N2,coordinates,lie)
    return {
        'date':'2026-12-08','version':'v0.38','field':'Q and rational function fields',
        'source_component_embeddings':'verify_fivefold_lv_components.L_embedding/V_embedding',
        'point_cover_A_B_k':['1','2','1'],
        'point_common_t_s_j_z_ell_n_k':['1','2','-3','4','-6','9','1'],
        'point_positive_coordinates':list(map(str,point)),
        'L_parameter_values_z_u_v_t':list(map(str,Lvalues)),
        'V_parameter_values_A_B_C_k':list(map(str,Vvalues)),
        'component_points_match_exactly':True,
        'all_126_intrinsic_Euler_directions_retained':True,
        'full_intrinsic_Jacobi_identity':True,
        'full_intrinsic_tangent_dimension':126-len(D),
        'G_orbit_dimension':gdim,'H_orbit_dimension':hdim,
        'selected_H_Lie_indices':selected,
        'H_orbit_constant_evaluation_rank':len(evaluation),
        'L_path':'vary z with t,s,k fixed',
        'V_path':'vary C at (A,B,C,k)=(1,2,-3,1)',
        'L_path_normal_derivative':encode({i:c for i,c in enumerate(dL) if c}),
        'V_path_normal_derivative':encode({i:c for i,c in enumerate(dV) if c}),
        'L_path_full_Euler_derivative':encode(euler(tL)),
        'V_path_full_Euler_derivative':encode(euler(tV)),
        'orbit_plus_L_path_rank':len(tangent_L),
        'orbit_plus_V_path_rank':len(tangent_V),
        'orbit_plus_both_paths_rank':len(full),
        'pure_path_quadratic_obstructions_zero':True,
        'all_136_quadratic_classes_span_dimension':len(quadratic_classes),
        'mixed_obstruction_cokernel':[[i,list(m),str(c)] for (i,m),c in sorted(mixed.items())],
        'mixed_obstruction_witness':[witness[0],list(witness[1]),'-28'],
        'G_stabilizer_Lie_relations':[encode(row) for row in Grelations],
        'H_stabilizer_Lie_relations':[encode(row) for row in Hrelations],
        'nilpotent_square_zero_rank':2,
        'semisimple_cubic_equals_itself_rank':2,
        'Lie_commutator':'[T,N]=N',
        'full_stabilizer':stabilizer,
        'additional_common_graph_samples':extra,
        'full_completed_local_ring_uses_two_formal_hypersurfaces_and_mixed_obstruction':True,
        'dense_common_boundary_orbit_uses_irreducible_saturation_dimension_14':True,
        'whole_global_LV_intersection_not_classified':True,
        'formal_proof_assistant_not_used':True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: complete L/V boundary node, dense 14-dimensional orbit, and full G/H stabilizers.')
