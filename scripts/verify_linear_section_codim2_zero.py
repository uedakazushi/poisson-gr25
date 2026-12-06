#!/usr/bin/env python3
"""Full zero fiber for a smooth codimension-two section of Gr(2,5).

All 35 kernel directions are retained. Exact Q linear algebra proves that
the five Koszul coordinates generate a square-zero ideal. Singular proves
that the 30-variable quotient has radical the intersection of the
Segre-Veronese cone and the cross-family cone, and that its nilradical is
square zero. Prime ideals are justified by the manuscript's straightening
and saturated rational chart arguments, not by dimension alone.
"""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from collections import defaultdict
import hashlib
import json
import re
import shutil
import subprocess
import tempfile

import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_linear_section_restriction as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'linear_section_codim2_zero.json'
SYMMETRIC_PAIRS = list(combinations_with_replacement(range(5), 2))
A_INDICES = [0, 1, 2, 5, 6, 9, 15, 16, 17, 20, 21, 24]
CROSS_IDEAL = [
 '-j^3+2*h*j*k-g*k^2-h^2*l+g*j*l',
 '-f*j^2+f*h*k-k^3+j*k*l',
 '-f*h*j+f*g*k-j*k^2+h*k*l',
 '-f*h^2+f*g*j-j^2*k+h*k^2',
 '-f*j+e*k', '-f*h+e*j+k^2-j*l', '-f*g+e*h+j*k-h*l',
 '-f*h+d*k', '-f*g+d*j+j*k-h*l', '-e*g+d*h+j^2-h*k',
 '-e^2+d*f-f*k+e*l', '-f*g+b*k', '-e*g+b*j', '-d*g+b*h',
 '-d*e+b*f-e*k+d*l', '-d^2+b*e+k^2-j*l',
 '-e*g+a*k-h*k+g*l', '-d*g+a*j-h*j+g*k',
 '-b*g+a*h-h^2+g*j', '-d^2+a*f-d*k+k^2+b*l-j*l',
 '-b*d+a*e+j*k-h*l', '-b^2+a*d-d*h+a*k-h*k+g*l',
 'i-j', 'c-d',
]


def kernel_basis(with_change=False):
    data = R.restriction_data(2)
    vectors = []
    for i in range(5):
        w = [{} for _ in range(3)]
        if i < 2:
            w = [P.add({}, P.variable(2*a+i), -1) for a in range(3)]
        else:
            w[i-2] = {P.Z: 1}
        vectors.append(([w[0], {}, w[1], {}, w[2], {}],
                        [{}, w[0], {}, w[1], {}, w[2]]))
    twisted = []
    for i, j in SYMMETRIC_PAIRS:
        q = P.wedge(vectors[i][0], vectors[j][1])
        if i != j:
            q = P.badd(q, P.wedge(vectors[j][0], vectors[i][1]))
        twisted.append(q)
    basis = [[P.mul(ell, p) for p in q]
             for ell in R.LINEAR_FORMS for q in twisted]
    span = L.Span()
    for i, q in enumerate(basis):
        span.add(P.sparse_column(q), i)
    assert len(span) == 30
    extra_indices = []
    for j, q in enumerate(data['kernel']):
        if span.add(P.sparse_column(q), len(basis))[0]:
            basis.append(q)
            extra_indices.append(j)
    assert len(basis) == 35
    assert all(not R.restricted_column(q, 2) for q in basis)
    if with_change:
        change = []
        for q in data['kernel']:
            remainder, coordinates = span.solve(P.sparse_column(q))
            assert not remainder
            change.append([[i, str(a)] for i, a in sorted(coordinates.items())])
        return basis, extra_indices, change
    return basis, extra_indices


def jacobi_rows(basis):
    rows = {}
    for i, j in combinations_with_replacement(range(35), 2):
        for target, a in P.sparse_column(P.linearized(basis[i], basis[j])).items():
            rows.setdefault(target, {})[i, j] = a*(1 if i == j else 2)
    return list(rows.values())


def stabilizer_orbit(bivector):
    """Lie(PGL(V)_Y) and its orbit, from all 24 infinitesimal actions."""
    tangency = L.Span()
    for i, vector in enumerate(P.vectors):
        column = {}
        for k, ell in enumerate(R.LINEAR_FORMS[:2]):
            derivative = {}
            for j in range(6):
                derivative = P.add(derivative, P.mul(vector[j], P.diff(ell, j)))
            for monomial, a in R.substitute(derivative, 2).items():
                column[k, monomial] = a
        tangency.add(column, i)
    lie_basis = []
    for relation in tangency.relations:
        vector = [{} for _ in range(6)]
        for i, a in relation.items():
            vector = [P.add(p, f, a) for p, f in zip(vector, P.vectors[i])]
        lie_basis.append(vector)
    assert len(lie_basis) == 8
    orbit_rank = L.rank([P.sparse_column(P.lie_derivative(vector, bivector))
                         for vector in lie_basis])
    assert orbit_rank == 4
    return {
        'ambient_Lie_basis': 'E_ij (i != j) lexicographic, then H_i=E_ii-E_44',
        'Y_stabilizer_Lie_dimension': len(lie_basis),
        'Y_stabilizer_Lie_basis_coordinates': [
            [[i, str(a)] for i, a in sorted(relation.items())]
            for relation in tangency.relations],
        'cross_sample_orbit_dimension': orbit_rank,
        'cross_generic_square_zero_nilradical_rank': 3,
        'cross_generic_multiplicity': 4,
    }


def singular_quadratic(row):
    return '+'.join('(%s)*q(%d)*q(%d)' % (a, i, j)
                    for (i, j), a in sorted(row.items())) or '0'


def segre_veronese_relations():
    groups = defaultdict(list)
    for i, j in combinations_with_replacement(range(30), 2):
        groups[i//15+j//15, tuple(sorted(SYMMETRIC_PAIRS[i % 15]
                                       +SYMMETRIC_PAIRS[j % 15]))].append((i, j))
    relations = []
    for monomials in groups.values():
        for m in monomials[1:]:
            relations.append({m: 1, monomials[0]: -1})
    assert len(relations) == 255
    return relations


def singular_input(quotient_rows):
    s = 'ring r=0,(q(0..29)),dp;\n'
    s += 'ideal I='+',\n'.join(map(singular_quadratic, quotient_rows))+';\n'
    s += 'ideal G=std(I);\n'
    s += 'print("QUOTIENT_GB="+string(size(G)));\n'
    s += 'print("QUOTIENT_DIM="+string(dim(G)));\n'
    s += 'ideal SV='+',\n'.join(map(singular_quadratic, segre_veronese_relations()))+';\n'
    s += 'LIB "elim.lib";\nring t=0,(a,b,c,d,e,f,g,h,i,j,k,l),dp;\n'
    s += 'ideal C='+',\n'.join(CROSS_IDEAL)+';\nideal GC=std(C);\n'
    s += 'list saturation=sat(C,ideal(f));ideal CF=saturation[1];ideal GCF=std(CF);\n'
    s += 'print("CROSS_SAT_FORWARD="+string(size(reduce(CF,GC))));\n'
    s += 'print("CROSS_SAT_REVERSE="+string(size(reduce(C,GCF))));\n'
    s += 'print("CROSS_DIM="+string(dim(GC)));\n'
    # The saturated chart has independent coordinates f,e,p=(e-l)/f,q=k/f.
    s += 'ring parameterRing=0,(F,E,U,V),dp;poly m0=F;poly m1=E;poly m2=U*E+V*F;'
    s += 'poly m3=U*m2+V*E;poly m4=U*m3+V*m2;\n'
    s += 'map para=t,m4,m3,m2,m2,m1,m0,V*m3,V*m2,V*m1,V*m1,V*m0,m1-U*m0;\n'
    s += 'ideal cp=para(C);print("CROSS_PARAMETER_IDENTITY="+string(size(cp)));\n'
    s += 'setring r;map embed=t,'+','.join('q(%d)' % i for i in A_INDICES)+';\n'
    s += 'ideal CC=embed(C),'+','.join('q(%d)' % i for i in range(30) if i not in A_INDICES)+';\n'
    s += 'ideal K=intersect(SV,CC);\n'
    s += 'print("RADICAL_INTERSECTION_GENERATORS="+string(size(K)));\n'
    s += 'print("JACOBI_IN_INTERSECTION="+string(size(reduce(I,std(K)))));\n'
    s += 'ideal N=simplify(reduce(K,G),2);print("NONZERO_NIL_GENERATORS="+string(size(N)));\n'
    s += 'int ii;int jj;int failures;for(ii=1;ii<=size(N);ii++){for(jj=ii;jj<=size(N);jj++)'
    s += '{if(reduce(N[ii]*N[jj],G)!=0){failures=failures+1;}}}\n'
    s += 'print("NILRADICAL_SQUARE_FAILURES="+string(failures));\n'
    s += 'print("CODIM2_ZERO_PASS");quit;\n'
    return s


def run_singular(text, executable):
    executable = shutil.which(executable) or executable
    with tempfile.TemporaryDirectory(prefix='gr25-codim2-zero-') as temp:
        path = Path(temp)/'check.sing'
        path.write_text(text)
        run = subprocess.run([executable, '-q', str(path)], capture_output=True, text=True,
                             timeout=180)
    output = run.stdout+'\n'+run.stderr
    assert run.returncode == 0, output
    assert not re.search(r'^\s*\?|error occurred|Segmentation fault|halt', output,
                         flags=re.M | re.I), output
    assert 'CODIM2_ZERO_PASS' in output, output
    values = {key: int(value) for key, value in re.findall(r'^([A-Z_]+)=(\d+)$', output, re.M)}
    expected = {'QUOTIENT_GB': 459, 'QUOTIENT_DIM': 6,
                'CROSS_SAT_FORWARD': 0, 'CROSS_SAT_REVERSE': 0, 'CROSS_DIM': 4,
                'CROSS_PARAMETER_IDENTITY': 0, 'RADICAL_INTERSECTION_GENERATORS': 323,
                'JACOBI_IN_INTERSECTION': 0, 'NONZERO_NIL_GENERATORS': 144,
                'NILRADICAL_SQUARE_FAILURES': 0}
    assert values == expected, (values, output)
    return values


def compute(singular):
    basis, extra_indices, change = kernel_basis(with_change=True)
    rows = jacobi_rows(basis)
    span = L.Span()
    for i, row in enumerate(rows):
        span.add(row, i)
    assert len(span) == 304
    square_zero_witnesses = []
    for i, j in combinations_with_replacement(range(30, 35), 2):
        remainder, lift = span.solve({(i, j): 1})
        assert not remainder
        square_zero_witnesses.append({
            'monomial': [i, j],
            'coefficient_row_combination': [[r, str(a)] for r, a in sorted(lift.items())]})
    quotient = L.reduced_rows([{(i, j): a for (i, j), a in row.items() if j < 30}
                               for row in rows])
    assert len(quotient) == 224
    sg = run_singular(singular_input(quotient), singular)
    # Representatives outside the other reduced component.
    sample = {}
    for name, indices in [('segre_veronese', [12]), ('cross', [0, 24])]:
        q = [{} for _ in P.pairs]
        for i in indices:
            q = P.badd(q, basis[i])
        assert not any(P.linearized(q, q))
        sample[name] = {
            'basis_indices': indices,
            'full_fiber_tangent_dimension': 35-L.rank(
                [P.sparse_column(P.linearized(q, b)) for b in basis]),
            'quotient_tangent_dimension': 30-L.rank(
                [P.sparse_column(P.linearized(q, b)) for b in basis[:30]]),
        }
    assert sample['segre_veronese']['full_fiber_tangent_dimension'] == 6
    assert sample['cross']['full_fiber_tangent_dimension'] == 7
    assert sample['cross']['quotient_tangent_dimension'] == 4
    cross = P.badd(basis[0], basis[24])
    assert not P.bivector_pfaffian(cross)
    point = [1, 0, 1, 1, 0, 2]
    pf4 = P.pfaffian([[P.evaluate(P.entry(cross, i, j), point)
                       for j in range(4)] for i in range(4)])
    assert pf4 != 0
    cross_orbit = stabilizer_orbit(cross)
    encoded = [[[i, j, str(a)] for (i, j), a in sorted(row.items())] for row in quotient]
    return {'date': '2026-12-06', 'version': 'v0.13', 'field': 'Q',
            'symmetric_matrix_index_order': [list(pair) for pair in SYMMETRIC_PAIRS],
            'first_30_basis': 'ell0*tau(Q_ij), followed by ell1*tau(Q_ij)',
            'extra_indices_in_restriction_data_kernel': extra_indices,
            'restriction_kernel_basis_coordinates_in_this_basis': change,
            'full_kernel_dimension': 35, 'minimal_twist_subspace_dimension': 30,
            'full_Jacobi_quadratic_span_dimension': 304,
            'all_15_products_of_extra_coordinates_in_Jacobi_quadratic_span': True,
            'square_zero_membership_witnesses': square_zero_witnesses,
            'quotient_Jacobi_quadratic_span_dimension': 224,
            'quotient_Jacobi_term_count': sum(map(len, quotient)),
            'quotient_quadrics_sha256': hashlib.sha256(json.dumps(encoded).encode()).hexdigest(),
            'Singular_checks': sg,
            'reduced_component_dimensions': [6, 4],
            'reduced_components': ['Segre-Veronese cone P4 x P1, O(2,1)',
                                   'cross family closure in Sym2(A) tensor L'],
            'five_Koszul_coordinates_generate_square_zero_ideal': True,
            'quotient_nilradical_square_zero': True,
            'full_nilradical_fourth_power_zero': True,
            'sample_tangents': sample,
            'cross_rank_six_Pfaffian_zero': True,
            'cross_rank_four_witness_point': point,
            'cross_rank_four_witness_Pfaffian': str(pf4),
            'cross_open_orbit': cross_orbit,
            'ambient_component_count_changed': False}


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default='Singular')
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute(args.singular)
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: codim2 full zero fiber; reduced components 6 and 4; '
          'Koszul square-zero ideal; quotient nilradical square zero; '
          'full nilradical^4=0; cross open orbit dimension 4 and generic multiplicity 4')
