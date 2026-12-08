#!/usr/bin/env python3
"""Two new dimension-15 components from affine Lie--Poisson E/F planes.

All 126 intrinsic Jacobi directions are retained.  The source E/F points are
reconstructed from the positive-model embeddings, then conjugated in all
Euler coefficients.  Three pairwise compatible tensors give an actual affine
two-plane.  Full tangent, orbit and family ranks at exact rational witnesses
certify the component dimensions.  A conjugacy invariant of the common
square-zero stabilizer pencil distinguishes its two generic unipotent types.

Component maximality, generic stabilizers, comparison with earlier components,
and inclusion of the entire irreducible D_E/D_F use the manuscript proofs.
The H-saturation of D_E/D_F alone is not asserted to be a full component.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import flint
import sympy as S
import verify_fivefold_cubic_obstructions as C
import verify_fivefold_lv_orbit_boundary as B
import verify_fivefold_rho_stabilizers as A

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT/'certificates/fivefold_lv_linear_samples.json'
CERTIFICATE = ROOT/'certificates/fivefold_ef_global.json'
P,V,L,Q = C.P,C.V,C.L,flint.fmpq

DATA = {
    'E': {
        'source':'E_exact_sample_1',
        'source_point':['4','1','-3','3','2','5','4'],
        'source_Q':[['1/3',0,0,0,0],[0,'1/4',0,0,'-1/2'],[0,0,1,0,0],
                    [1,0,0,3,0],[0,1,0,0,2]],
        'theta':{34:16,35:32,50:18,51:18,53:6,54:-8,64:-8,
                 69:48,83:-12,89:48,94:6,97:16,101:6,102:8,
                 107:-48,116:36,118:-36,121:36},
        'constant':{108:-1,109:'-4/3',122:'3/4',123:1},
        'linear':{34:1,35:'4/3',50:'3/4',51:1},
        'S_diagonal':['1','-4/3'], 'r':['3/4','1'],
        'pencil_invariant':'-3/16', 'rank_four_minor':'20736',
    },
    'F': {
        'source':'F_exact_sample_2',
        'source_point':['1','0','0','1','0','3','0'],
        'source_Q':[[1,0,0,0,0],[0,1,0,0,'-1/2'],[0,0,1,-1,0],
                    [1,0,0,1,0],[0,1,0,0,'1/2']],
        'theta':{29:1,32:-2,34:1,35:2,48:-2,50:2,51:1,64:-1,
                 69:1,89:1,94:1,107:-1,116:1,118:-1,121:1},
        'constant':{108:-1,109:-1,122:1,123:1},
        'linear':{32:-1,34:1,35:1,48:-1,50:1,51:1},
        'S_diagonal':['1','-1'], 'r':['1','1'],
        'pencil_invariant':'0', 'rank_four_minor':'64',
    },
}


def family(name,u,v):
    """Return the complete sparse Euler row theta + u*C + v*L over SymPy."""
    data = DATA[name]
    result = {}
    for key,scalar in [('theta',S.Integer(1)),('constant',S.sympify(u)),
                       ('linear',S.sympify(v))]:
        for i,value in data[key].items():
            result[i] = result.get(i,0)+scalar*S.Rational(str(value))
    return {i:S.factor(value) for i,value in result.items() if S.cancel(value) != 0}


def encode(row):
    return [[int(i),str(c)] for i,c in sorted(row.items()) if c]


def matrix_encode(matrix):
    return [[str(c) for c in row] for row in matrix.tolist()]


def rank_witness(columns):
    span = L.Span()
    for i,column in enumerate(columns):
        span.add(column,i)
    rows,selected = sorted(span.pivots),span.selected
    minor = flint.fmpq_mat([[columns[i].get(key,Q(0)) for i in selected]
                            for key in rows]).det()
    assert minor
    def key_encode(key):
        if isinstance(key,tuple):
            return [key[0],list(key[1])]
        return key
    return span, {
        'rank':len(span), 'selected_columns':selected,
        'selected_rows':[key_encode(key) for key in rows],
        'nonzero_minor':str(minor),
        'all_column_relations':[encode(r) for r in span.relations],
    }


def positive_values(values):
    t,s,j,z,ell,n,k = map(Q,values)
    point = [Q(0)]*25
    replacements = {0:n-t+k-2*s-z,1:2*s,2:-2*s,3:ell-k/4,
                    5:z,11:j+k/4,12:k,13:s-k/4,15:k/2,19:t,
                    22:2*s*s-t*z-k*k/8}
    for i,value in replacements.items():
        point[i] = value
    return point


def compute():
    E,weights,bases,D0,N1,N2 = C.local_basis()
    _,_,_,lie = C.C.chart_model()
    coordinates = L.Span()
    for i,tensor in enumerate(E):
        coordinates.add(P.sparse_column(tensor),i)
    def euler(tensor):
        remainder,row = coordinates.solve(P.sparse_column(tensor))
        assert not remainder
        return row
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    source = {s['label']:s for s in json.loads(INPUT.read_text())['samples']}
    tau,sigma = S.symbols('tau sigma')
    report = {}
    for name,data in DATA.items():
        rows = [{i:Q(str(c)) for i,c in data[key].items()}
                for key in ('theta','constant','linear')]
        tensors = [V.combine(row,E) for row in rows]
        assert [{weights[i] for i in row} for row in rows] == [{1},{0},{1}]
        for i,j in combinations_with_replacement(range(3),2):
            assert not any(P.linearized(tensors[i],tensors[j]))
        sample = source[data['source']]
        assert sample['common_t_s_j_z_ell_n_k'] == data['source_point']
        point = positive_values(sample['common_t_s_j_z_ell_n_k'])
        tensor,_ = B.reconstruct_with_derivative(
            point,[Q(0)]*25,E,weights,bases[0],D0,N1,N2)
        assert not any(P.linearized(tensor,tensor))
        original = euler(tensor)
        change = S.Matrix(sample['symplectic_Q'])
        assert change == S.Matrix(data['source_Q'])
        radical = S.eye(5)[:,2]
        assert change.T*omega*change == omega and change.det() == 1
        assert change*radical == radical
        A.equal(A.pullback(change,{i:S.Rational(str(c)) for i,c in original.items()},S.Integer(1)),
                {i:S.Rational(str(c)) for i,c in rows[0].items()})
        A.equal({int(i):S.Rational(c) for i,c in sample['full_Euler_pullback']},
                {i:S.Rational(str(c)) for i,c in rows[0].items()})

        Sform = S.diag(*map(S.Rational,data['S_diagonal']))
        r = S.Matrix([list(map(S.Rational,data['r']))])
        N,M = S.zeros(5),S.zeros(5)
        for i in range(2):
            N[i,i+3] = Sform[i,i]
            M[2,i+3] = r[0,i]
        assert all(X*Y == S.zeros(5) for X in (N,M) for Y in (N,M))
        assert N.rank() == 2 and M.rank() == 1
        assert S.Matrix.hstack(*N.nullspace()) == S.eye(5)[:,:3]
        assert M*radical == N*radical == S.zeros(5,1)
        assert M.columnspace()[0] in [radical, S.Rational(data['r'][0])*radical]
        for X in (N,M):
            assert X.T*omega+omega*X == S.zeros(5)
        group = S.eye(5)+tau*N+sigma*M
        assert group.T*omega*group == omega and group.det() == 1
        for row in rows:
            A.equal(A.pullback(group,{i:S.Rational(str(c)) for i,c in row.items()},S.Integer(1)),
                    {i:S.Rational(str(c)) for i,c in row.items()})
        invariant = (r*Sform.inv()*r.T)[0]
        assert invariant == S.Rational(data['pencil_invariant'])

        witnesses = []
        for u in (0,1):
            row = dict(rows[0]);L.accumulate(row,rows[1],Q(u))
            q = V.combine(row,E)
            derivative,jacobian = rank_witness([
                P.sparse_column(P.linearized(q,e)) for e in E])
            assert len(derivative) == 111
            orbit_columns = [euler(P.lie_derivative(field,q)) for field in lie]
            gspan,gcert = rank_witness(orbit_columns)
            assert len(gspan) == 13
            matrices = [B.lie_matrix(a) for a in gspan.relations]
            pencil_span = S.Matrix.hstack(S.Matrix(N).reshape(25,1),S.Matrix(M).reshape(25,1))
            assert pencil_span.rank() == 2
            assert all(pencil_span.row_join(m.reshape(25,1)).rank() == 2 for m in matrices)
            hspan,hcert = rank_witness(orbit_columns+[row])
            assert len(hspan) == (13 if u == 0 else 14)
            _,familycert = rank_witness(orbit_columns+[row,rows[1],rows[2]])
            assert familycert['rank'] == 15
            if u == 1:
                _,linecert = rank_witness(orbit_columns+[row,rows[2]])
                assert linecert['rank'] == 15
                chart = S.Matrix(5,5,lambda i,j:S.Rational(str(
                    P.evaluate(P.entry(q,i,j),[1,1,1,1,1,0]))))
                assert chart.rank() == 4 and chart[:4,:4].det() == S.Rational(data['rank_four_minor'])
            witnesses.append({'plane_parameters_u_v':[u,0],
                'full_tangent_dimension':126-len(derivative),
                'full_Jacobian_certificate':jacobian,
                'G_orbit_certificate':gcert,'H_orbit_certificate':hcert,
                'H_plus_plane_certificate':familycert,
                'G_stabilizer_Lie_relations':[encode(a) for a in gspan.relations],
                'G_stabilizer_Lie_matrices':[matrix_encode(m) for m in matrices]})
        report[name] = {
            'source_label':data['source'],
            'source_common_t_s_j_z_ell_n_k':sample['common_t_s_j_z_ell_n_k'],
            'source_positive_25_coordinates':list(map(str,point)),
            'source_full_Euler_coordinates':encode(original),
            'symplectic_conjugation':matrix_encode(change),
            'theta_Euler':encode(rows[0]),'constant_Euler':encode(rows[1]),
            'linear_Euler':encode(rows[2]),'all_six_polarized_Jacobi_zero':True,
            'two_plane':'theta + u*constant + v*linear',
            'all_family_members_fixed_by_Ga2':True,
            'nilpotent_generators_N_M':[matrix_encode(N),matrix_encode(M)],
            'all_generator_products_zero':True,
            'common_kernel_basis':matrix_encode(S.eye(5)[:,:3]),
            'quotient_symmetric_matrix':matrix_encode(Sform),
            'rank_one_covector':list(map(str,r)),
            'pencil_invariant_r_S_inverse_r':str(invariant),
            'unique_rank_one_line_uses_manuscript_pencil_proof':True,
            'exact_smooth_witnesses':witnesses,
            'rank_four_chart_point':[1,1,1,1,1],
            'rank_four_minor_at_u1_v0':data['rank_four_minor'],
            'generic_G_H_stabilizer_identity_components':['Ga^2','Ga^2'],
            'generic_G_H_orbit_dimensions':[13,14],
            'new_full_component_dimension':15,'generic_multiplicity':1,
            'entire_D_inclusion_uses_irreducibility_and_unique_smooth_component':True,
        }
    dependencies = [INPUT,Path(__file__),Path(C.__file__),Path(B.__file__),Path(A.__file__)]
    return {
        'date':'2026-12-08','version':'v0.39','field':'Q and rational function fields',
        'all_126_intrinsic_Euler_directions_retained':True,
        'input_and_direct_source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                                         for p in dependencies},
        'components':report,
        'pencil_conjugacy_types_distinguished_by_zero_nonzero_invariant':True,
        'comparison_with_old_components_uses_manuscript_generic_stabilizer_theorems':True,
        'new_full_components':2,'fivefold_component_lower_bound':22,
        'fivefold_dimension_distribution':{'21':1,'17':2,'16':5,'15':14},
        'full_fivefold_exhaustiveness_not_claimed':True,
        'full_finite_stabilizers_not_claimed':True,
        'entire_constant_A10_inclusion_not_claimed':True,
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
    print('PASS: E/F affine planes, full smooth dimension 15, and two distinct generic Ga2 stabilizer pencils.')
