#!/usr/bin/env python3
"""Exact linear Poisson representatives of three selected E/F samples.

The input full Euler coordinates and projective stabilizer matrices come from
fivefold_lv_orbit_boundary.json.  This supplemental verifier independently
checks symplectic changes of basis, the full Euler pullbacks, homogeneity,
Jacobi, and the resulting split metabelian five-dimensional Lie algebras.
It makes no claim about a whole E/F family or its global component membership.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_rho_stabilizers as A
import verify_fivefold_rho_leaves as R
import verify_fivefold_constant_strata as C

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT/'certificates/fivefold_lv_orbit_boundary.json'
CERTIFICATE = ROOT/'certificates/fivefold_lv_linear_samples.json'
LABELS = ('E_exact_sample_1', 'F_exact_sample_1', 'F_exact_sample_2')


def matrix_encode(matrix):
    return [[str(v) for v in row] for row in matrix.tolist()]


def vector_encode(vector):
    return [str(v) for v in vector]


def compute():
    source = json.loads(INPUT.read_text())
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    radical = S.Matrix([0,0,1,0,0])
    E, weights, _, _ = C.chart_model()
    variables = S.symbols('a b c d e')
    reports = []
    for sample in source['additional_common_graph_samples']:
        if sample['label'] not in LABELS:
            continue
        stabilizer = S.Matrix(sample['H_semisimple_generator_trace_zero_projective_lift'])
        plus = (stabilizer-S.Rational(2,5)*S.eye(5)).nullspace()
        minus = (stabilizer+S.Rational(3,5)*S.eye(5)).nullspace()
        assert stabilizer*radical == S.Rational(2,5)*radical
        assert len(plus) == 3 and len(minus) == 2
        chosen, span = [], S.Matrix(radical)
        for vector in plus:
            if span.row_join(vector).rank() > span.cols:
                chosen.append(vector)
                span = span.row_join(vector)
        assert len(chosen) == 2
        U, V = S.Matrix.hstack(*chosen), S.Matrix.hstack(*minus)
        assert U.T*omega*U == V.T*omega*V == S.zeros(2)
        V = V*(U.T*omega*V).inv()
        Q = S.Matrix.hstack(U[:,0],U[:,1],radical,V[:,0],V[:,1])
        assert Q.T*omega*Q == omega and Q.det() == 1
        assert Q.inv()*stabilizer*Q == S.diag(
            S.Rational(2,5), S.Rational(2,5), S.Rational(2,5),
            -S.Rational(3,5), -S.Rational(3,5))
        row = {i:S.Rational(v) for i,v in sample['full_Euler_coordinates']}
        canonical = A.pullback(Q,row,S.Integer(1))
        assert set(weights[i] for i in canonical) == {1}
        matrix = R.chart_matrix(canonical,E,variables).applyfunc(S.factor)
        assert all(S.Poly(v,*variables).total_degree() <= 1 for v in matrix)
        assert matrix.subs(dict.fromkeys(variables,0)) == S.zeros(5)
        coeff = [[[S.diff(matrix[i,j],variables[k]) for k in range(5)]
                  for j in range(5)] for i in range(5)]
        ads = [S.Matrix(5,5,lambda k,j:coeff[i][j][k]) for i in range(5)]
        for i in range(5):
            for j in range(i+1,5):
                expected = sum((coeff[i][j][k]*ads[k] for k in range(5)),S.zeros(5))
                assert ads[i]*ads[j]-ads[j]*ads[i] == expected

        def bracket(v,w):
            return sum((v[i]*w[j]*S.Matrix(coeff[i][j])
                        for i in range(5) for j in range(5)),S.zeros(5,1))

        derived = S.Matrix.hstack(*[S.Matrix(coeff[i][j])
                                   for i in range(5) for j in range(i+1,5)])
        dbasis = derived.columnspace()
        assert len(dbasis) == 3
        assert all(bracket(v,w) == S.zeros(5,1) for v in dbasis for w in dbasis)
        center_matrix = S.Matrix.vstack(*[
            S.Matrix(5,5,lambda k,i:coeff[i][j][k]) for j in range(5)])
        killing = S.Matrix(5,5,lambda i,j:S.trace(ads[i]*ads[j]))
        assert center_matrix.rank() == 5 and killing.rank() == 2
        DM = S.Matrix.hstack(*dbasis)
        span, chosen = DM, []
        for i in range(5):
            vector = S.eye(5)[:,i]
            if span.row_join(vector).rank() > span.cols:
                chosen.append(i)
                span = span.row_join(vector)
        assert len(chosen) == 2
        actions = [S.Matrix.hstack(*[DM.gauss_jordan_solve(ads[i]*v)[0]
                                    for v in dbasis]) for i in chosen]
        assert actions[0]*actions[1] == actions[1]*actions[0]
        joint_weights = []
        for _, mult, vectors in (actions[0]+2*actions[1]).eigenvects():
            assert mult == 1
            vector = vectors[0]
            nonzero = next(i for i in range(3) if vector[i])
            weight = [S.simplify((M*vector)[nonzero]/vector[nonzero]) for M in actions]
            assert all(M*vector == value*vector for M,value in zip(actions,weight))
            joint_weights.append(weight)
        assert len(joint_weights) == 3
        relations = S.Matrix(joint_weights).T.nullspace()
        assert len(relations) == 1
        # Shift the first quotient lift by a derived vector.  Since the derived
        # ideal is abelian, this kills the bracket without changing the actions.
        commutator = S.Matrix(coeff[chosen[0]][chosen[1]])
        correction = DM*actions[1].inv()*DM.gauss_jordan_solve(commutator)[0]
        first_lift = S.eye(5)[:,chosen[0]]+correction
        second_lift = S.eye(5)[:,chosen[1]]
        assert bracket(first_lift,second_lift) == S.zeros(5,1)
        reports.append({
            'label':sample['label'],
            'common_t_s_j_z_ell_n_k':sample['common_t_s_j_z_ell_n_k'],
            'symplectic_Q':matrix_encode(Q),
            'full_Euler_pullback':A.encode(canonical),
            'linear_Poisson_upper':{
                str(variables[i])+str(variables[j]):str(matrix[i,j])
                for i in range(5) for j in range(i+1,5)},
            'derived_series_dimensions':[5,3,0],
            'center_dimension':0,
            'Killing_rank':2,
            'derived_basis':[vector_encode(v) for v in dbasis],
            'quotient_coordinate_indices':chosen,
            'quotient_actions_on_derived':[matrix_encode(M) for M in actions],
            'three_joint_weights':[vector_encode(w) for w in joint_weights],
            'weight_relation':vector_encode(relations[0]),
            'commuting_quotient_lifts':[vector_encode(first_lift),vector_encode(second_lift)],
            'split_metabelian_verified':True,
        })
    assert tuple(rec['label'] for rec in reports) == LABELS
    dependencies = [INPUT,Path(__file__),Path(A.__file__),Path(R.__file__),Path(C.__file__)]
    return {
        'date':'2026-12-08','version':'v0.38',
        'scope':'exact computations at three selected samples only',
        'input_certificate':str(INPUT.relative_to(ROOT)),
        'direct_input_and_source_sha256':{
            str(path.relative_to(ROOT)):sha256(path.read_bytes()).hexdigest()
            for path in dependencies},
        'all_full_Euler_pullbacks_verified':True,
        'all_linear_Jacobi_identities_verified':True,
        'whole_E_F_families_not_classified':True,
        'global_component_identification_not_claimed':True,
        'formal_proof_assistant_not_used':True,
        'samples':reports,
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
    print('PASS: exact linearization and split metabelian Lie algebras for three selected E/F samples.')
