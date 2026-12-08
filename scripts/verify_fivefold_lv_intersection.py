#!/usr/bin/env python3
"""Full positive-fibre local node at a general L/V intersection point.

Regenerate all 127 equations in all 25 normal directions, restrict their
Jacobian to the entire three-parameter intersection cover, and certify an
ordinary crossing of the full scheme by a rank-20 minor and a nonzero
cokernel-valued mixed Hessian.  Several exceptional points have smaller
Jacobian rank; their ranks do not classify their local components or
nilpotent structure.  The formal node-recognition lemma is in the manuscript.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_positive_model as M

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lv_intersection.json'
Q = flint.fmpq


def intersection_embedding(ctx):
    A,B,k = ctx.gens()
    C = 3*(A-B)
    value = [ctx.constant(0)]*25
    entries = {0:C*C-A*A+k-2*A*B-B*B,1:2*A*B,2:-2*A*B,
               3:B*C-Q(1,4)*k,5:B*B,11:A*C+Q(1,4)*k,
               12:k,13:A*B-Q(1,4)*k,15:Q(1,2)*k,19:A*A,
               22:A*A*B*B-Q(1,8)*k*k}
    for i,v in entries.items():
        value[i] = v
    return value


def exact_matrix(rows):
    return S.Matrix([[S.Rational(str(a)) for a in row] for row in rows])


def point_jacobian(jacobian, values):
    return [[p(*map(Q, values)) for p in row] for row in jacobian]


def compute():
    model,big,equations = M.reconstruct()
    assert model == json.loads(M.CERTIFICATE.read_text())
    ctx = flint.fmpq_mpoly_ctx.get(('A','B','k'))
    embedding = intersection_embedding(ctx)
    assert len(equations) == 127
    assert all(not p.compose(*embedding) for p in equations)
    jacobian = [[p.derivative(i).compose(*embedding) for i in range(25)]
                for p in equations]
    assert len(jacobian) == 127 and all(len(row) == 25 for row in jacobian)
    records = []
    samples = [
        ('node', (1,2,0), 20),
        ('equal_roots_extra_tangent', (1,1,0), 19),
        ('opposite_roots_extra_tangent', (1,-1,0), 19),
        ('first_axis', (1,0,0), 16),
        ('second_axis', (0,1,0), 16),
        ('first_axis_nonzero_k', (1,0,1), 20),
        ('second_axis_nonzero_k', (0,1,1), 20),
        ('x13_zero_general_sample', (1,2,8), 19),
        ('x13_zero_equal_sample', (1,1,4), 17),
        ('x13_zero_opposite_sample', (1,-1,-4), 18),
    ]
    for name,values,expected in samples:
        matrix = point_jacobian(jacobian, values)
        ranks = [flint.fmpq_mat(matrix[:n]).rank() for n in (3,52,116,127)]
        assert ranks[-1] == expected
        records.append({'name':name,'cover_parameters':list(values),
                        'full_positive_coordinates':[str(p(*map(Q,values))) for p in embedding],
                        'Jacobian_ranks_through_weights_2_to_5':ranks,
                        'full_positive_tangent_dimension':25-ranks[-1]})

    # Two additional closed supports in the seven-coordinate graph.  Their
    # dimensions and irreducibility are proved in the graph section; full
    # Jacobian rank 22 at the displayed general points identifies each with
    # a reduced three-dimensional component of the entire positive fibre.
    extra_records = []
    extra_samples = [
        ('E_special', (-1,0,1,1,1,0,0), 21),
        ('F_first', (1,0,0,1,0,3,0), 22),
        ('E_general', (4,1,-3,3,2,5,4), 22),
        ('F_general', (3,1,-1,3,1,'17/3',4), 22),
    ]
    for name,parameters,expected in extra_samples:
        t,s,j,z,ell,n,k = map(Q,parameters)
        point = [Q(0)]*25
        entries = {0:n-t+k-2*s-z,1:2*s,2:-2*s,3:ell-k/4,5:z,
                   11:j+k/4,12:k,13:s-k/4,15:k/2,19:t,
                   22:2*s*s-t*z-k*k/8}
        for i,value in entries.items():
            point[i] = value
        assert all(not polynomial(*point) for polynomial in equations)
        matrix = [[polynomial.derivative(i)(*point) for i in range(25)]
                  for polynomial in equations]
        ranks = [flint.fmpq_mat(matrix[:n]).rank() for n in (3,52,116,127)]
        assert ranks[-1] == expected
        exact = exact_matrix(matrix)
        _,columns = exact.rref()
        _,rows = exact.T.rref()
        minor = exact[list(rows),list(columns)].det()
        assert len(rows) == len(columns) == expected and minor != 0
        extra_records.append({
            'name':name,'common_coordinates_t_s_j_z_ell_n_k':list(map(str,parameters)),
            'full_positive_coordinates':list(map(str,point)),
            'all_127_equations_vanish':True,
            'Jacobian_ranks_through_weights_2_to_5':ranks,
            'Jacobian_minor_rows':list(rows),'Jacobian_minor_columns':list(columns),
            'Jacobian_minor':str(minor),'full_positive_tangent_dimension':25-expected})

    # A genuine smooth point of the known intersection, distinct from both
    # old smooth component samples.  Its full Jacobian has rank twenty.
    values = (1,2,0)
    point = [p(*map(Q,values)) for p in embedding]
    J = exact_matrix(point_jacobian(jacobian,values))
    _,columns = J.rref()
    _,rows = J.T.rref()
    assert list(rows) == list(range(20))
    assert list(columns) == [0,1,2,3,4,5,6,7,8,9,10,12,14,16,17,18,20,21,23,24]
    minor_matrix = J[list(rows),list(columns)]
    minor = minor_matrix.det()
    assert minor == S.Rational(7482123969036110948648402026496,27)

    # q=tz-s^2 and a=j-3(t-s) are transverse branch parameters in the
    # known reduced union on t!=0.  These are their coordinate tangent
    # vectors at (t,s,k,q,a)=(1,2,0,0,0).
    left = {0:8,3:-3,5:1,22:-1}
    right = {0:-6,3:2,11:1}
    lv = S.Matrix([left.get(i,0) for i in range(25)])
    rv = S.Matrix([right.get(i,0) for i in range(25)])
    assert J*lv == S.zeros(127,1) and J*rv == S.zeros(127,1)
    mixed = []
    for polynomial in equations:
        first = sum((c*polynomial.derivative(i) for i,c in left.items()),big.constant(0))
        value = sum((c*first.derivative(i)(*point) for i,c in right.items()),Q(0))
        mixed.append(S.Rational(str(value)))
    mixed = S.Matrix(mixed)
    witness = 20
    coefficients = J[witness,list(columns)]*minor_matrix.inv()
    assert J[witness,:]-coefficients*J[list(rows),:] == S.zeros(1,25)
    obstruction = mixed[witness]-(coefficients*mixed[list(rows),:])[0]
    assert obstruction == -S.Rational(68354707142899811536799552,445969341339833196917081)
    augmented = minor_matrix.row_join(mixed[list(rows),:])
    augmented = augmented.col_join(J[witness,list(columns)].row_join(S.Matrix([[mixed[witness]]])))
    assert augmented.det() == minor*obstruction != 0

    # At the initially suggested intersection point one additional tangent
    # direction lies outside the seven-coordinate graph.  This is a tangent
    # statement only; it is not asserted to integrate to another branch.
    extra_values = (1,1,0)
    extra_J = exact_matrix(point_jacobian(jacobian,extra_values))
    extra = {0:12,1:-6,2:6,3:8,4:4,6:1,7:-1,12:-4,14:1,17:4,18:1}
    extra_vector = S.Matrix([extra.get(i,0) for i in range(25)])
    assert extra_J*extra_vector == S.zeros(127,1)
    assert extra_vector[18] == 1  # x18 vanishes on the entire common graph.
    assert len(extra_J.nullspace()) == 6
    return {
        'version':'v0.38','date':'2026-12-08','field':'Q',
        'source_positive_model_sha256':sha256(M.CERTIFICATE.read_bytes()).hexdigest(),
        'source_LV_component_certificate_sha256':sha256((ROOT/'certificates/fivefold_lv_components.json').read_bytes()).hexdigest(),
        'intersection_cover_variables':['A','B','k'],
        'intersection_cover_t_s_z_j_ell_n':['A^2','A*B','B^2','3*A*(A-B)','3*B*(A-B)','9*(A-B)^2'],
        'intersection_all_127_equations_vanish_identically':True,
        'full_Jacobian_shape':[127,25],
        'intersection_Jacobian_polynomial_terms':sum(len(p) for row in jacobian for p in row),
        'intersection_Jacobian_sha256':M.digest_polynomials([p for row in jacobian for p in row]),
        'exact_sample_ranks':records,
        'exact_extra_graph_point_ranks':extra_records,
        'node_witness':{
            'cover_parameters':list(values),
            'common_coordinates_t_s_j_z_ell_n_k':[1,2,-3,4,-6,9,0],
            'full_positive_coordinates':list(map(str,point)),
            'Jacobian_rank':20,'Jacobian_minor_rows':list(rows),
            'Jacobian_minor_columns':list(columns),'Jacobian_minor':str(minor),
            'L_transverse_tangent':[[i,c] for i,c in left.items()],
            'V_transverse_tangent':[[i,c] for i,c in right.items()],
            'Hessian_witness_equation_index':witness,
            'gradient_dependency_coefficients':[[i,str(c)] for i,c in zip(rows,coefficients) if c],
            'gradient_dependency_checked_in_all_25_columns':True,
            'mixed_Hessian_mod_Jacobian_image':str(obstruction),
            'augmented_21_by_21_determinant':str(augmented.det()),
            'full_completed_positive_local_ring':'C[[r1,r2,r3,q,a]]/(q*a)',
            'scheme_equality_to_known_reduced_union_uses_formal_node_recognition':True,
            'nonempty_Zariski_open_of_intersection_with_same_full_node_type':True},
        'specified_equal_point_extra_tangent':{
            'cover_parameters':list(extra_values),
            'full_tangent_dimension':6,'known_reduced_union_tangent_dimension':5,
            'extra_vector':[[i,c] for i,c in extra.items()],
            'outside_common_graph_because_x18':1,
            'integrability_or_additional_component_not_inferred':True},
        'generic_full_Jacobian_rank_on_nonvertex_intersection':20,
        'generic_upper_bound_uses_known_closed_node_tangent_space':True,
        'complete_Jacobian_rank_stratification_not_claimed':True,
        'special_point_reducedness_and_component_classification_not_claimed':True,
        'full_relative_zero_weight_directions_not_included':True,
        'finite_field_or_numerical_rank_not_used':True,
        'formal_proof_assistant_not_used':True}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full positive-fibre node on a nonempty intersection open, exact exceptional tangent ranks.')
