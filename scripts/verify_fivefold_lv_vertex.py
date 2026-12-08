#!/usr/bin/env python3
"""Full positive-fibre bounds at the nonzero L/V vertex line.

Reconstruct all 127 equations over Q, eliminate the ten independent linear
equations to second order at k=4, and compute the 41 quadratic initial
obstructions in the remaining 15 tangent variables.  A rational Singular
Groebner basis has dimension four and degree six.  Both numbers are checked
independently from its leading monomials: the three maximum standard
coordinate spaces have localized lengths 1,4,1.

The manuscript combines this upper bound with the known L/V components and
the fixed-evaluation fibre of C^K_17.  It proves dimension four, multiplicity
six, and precisely three top-dimensional formal branches, but does not
claim that this quadratic ideal is the whole tangent cone or that smaller
branches and embedded components are absent.

No exploration cache or expanded polynomial export is an input.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import shutil
import subprocess
import tempfile
import time
import flint
import sympy as S
import verify_fivefold_positive_model as M
import verify_fivefold_lv_positive_local as L
import verify_fivefold_cubic_obstructions as C
import verify_fivefold_rho_stabilizers as A

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lv_vertex.json'
Q = flint.fmpq


def digest(value):
    return sha256(json.dumps(value, separators=(',', ':'), sort_keys=True).encode()).hexdigest()


def vertex_coordinates(k):
    point = [Q(0)]*25
    for i, a in {0:k, 3:-k/4, 11:k/4, 12:k, 13:-k/4,
                 15:k/2, 22:-k*k/8}.items():
        point[i] = a
    return point


def quadratic_model(equations):
    point = vertex_coordinates(Q(4))
    values, rows = L.evaluate_jacobian(equations, [(v,Q(0)) for v in point])
    assert all(v == L.ZERO for v in values)
    reduced, pivots, selected = L.rref(rows)
    assert pivots == [4,6,8,10,16,17,18,21,23,24]
    assert selected == [3,4,5,7,8,9,10,11,12,13]
    assert all(not b for row in rows for a,b in row)
    free = [i for i in range(25) if i not in pivots]
    kernel = []
    for j in free:
        v = [Q(0)]*25
        v[j] = Q(1)
        for i, k in enumerate(pivots):
            v[k] = -reduced[i][j][0]
        assert all(sum((a*v[k] for k,(a,b) in enumerate(row)),Q(0)) == 0
                   for row in rows)
        kernel.append(v)
    minor = L.determinant([[rows[i][j] for j in pivots] for i in selected])
    assert minor == (Q(-1743783748992),Q(0))
    ctx = flint.fmpq_mpoly_ctx.get(tuple('u'+str(i) for i in range(15)))
    us, zero = ctx.gens(), ctx.constant(0)
    linear = [sum((kernel[j][i]*us[j] for j in range(15)),zero) for i in range(25)]
    quadratics = []
    for equation in equations:
        quad = zero
        for exponents, coefficient in equation.to_dict().items():
            sparse = [(i,n) for i,n in enumerate(exponents) if n]
            if sum(n for i,n in sparse if not point[i]) > 2:
                continue
            polynomial = [ctx.constant(coefficient), zero, zero]
            for i,n in sparse:
                factor = [ctx.constant(point[i]**n), n*point[i]**(n-1)*linear[i],
                          ((n*(n-1)//2)*point[i]**(n-2)*linear[i]**2) if n >= 2 else zero]
                polynomial = [sum((polynomial[j]*factor[d-j] for j in range(d+1)),zero)
                              for d in range(3)]
            quad += polynomial[2]
        quadratics.append(quad)
    block = S.Matrix([[S.Rational(str(rows[i][j][0])) for j in pivots] for i in selected])
    inverse = block.inv()
    obstructions = []
    for i,row in enumerate(rows):
        coefficients = S.Matrix([[S.Rational(str(row[j][0])) for j in pivots]])*inverse
        quad = quadratics[i]-sum((Q(str(coefficients[j]))*quadratics[n]
                                 for j,n in enumerate(selected)),zero)
        if quad:
            assert all(sum(m) == 2 for m in quad.to_dict())
            obstructions.append(quad)
    monomials = sorted(set().union(*(set(p.to_dict()) for p in obstructions)))
    matrix = flint.fmpq_mat([[p.to_dict().get(m,0) for m in monomials] for p in obstructions])
    rr, rank = matrix.rref()
    assert rank == 41
    basis = [ctx.from_dict({m:rr[i,j] for j,m in enumerate(monomials) if rr[i,j]})
             for i in range(rank)]
    record = {'point_k':4, 'point':list(map(str,point)),
              'Jacobian_rank':10, 'tangent_dimension':15,
              'selected_rows_0_based':selected, 'pivot_columns_0_based':pivots,
              'minor':str(minor[0]), 'free_columns_0_based':free,
              'kernel_basis':[[str(a) for a in v] for v in kernel],
              'quadratic_initial_equation_rank':rank,
              'quadratic_basis_sha256':digest(list(map(str,basis)))}
    return record, basis


def monomial_certificate(exponents):
    n = 15
    supports = [sum(1 << i for i,a in enumerate(m) if a) for m in exponents]
    assert all(supports)
    def standard_spaces(d):
        return [c for c in combinations(range(n),d)
                if not any((s & sum(1 << i for i in c)) == s for s in supports)]
    spaces = standard_spaces(4)
    assert not standard_spaces(5)
    assert spaces == [(0,3,7,14),(0,4,12,14),(4,9,12,14)]
    result = []
    for free in spaces:
        others = [j for j in range(n) if j not in free]
        localized = [tuple(m[j] for j in others) for m in exponents]
        # Localizing the free coordinates turns the leading ideal into a
        # monomial ideal with finite colength in the complementary variables.
        def allowed(m):
            return not any(all(a <= b for a,b in zip(g,m)) for g in localized)
        basis = {(0,)*len(others)}
        pending = list(basis)
        while pending:
            m = pending.pop()
            for j in range(len(others)):
                u = list(m)
                u[j] += 1
                u = tuple(u)
                if u not in basis and allowed(u):
                    basis.add(u)
                    pending.append(u)
                    assert len(basis) < 1000
        result.append({'free_variables':list(free), 'complement_variables':others,
                       'localized_standard_monomials':list(map(list,sorted(basis))),
                       'localized_length':len(basis)})
    assert [v['localized_length'] for v in result] == [1,4,1]
    return result


def groebner_bound(singular, basis):
    script = 'ring R=0,('+','.join('u'+str(i) for i in range(15))+'),dp;\n'
    script += 'ideal I='+',\n'.join(map(str,basis))+';\nideal G=std(I);\n'
    script += 'print("DIM="+string(dim(G)));print("DEG="+string(mult(G)));\n'
    script += 'print("SIZE="+string(size(G)));print("HILB="+string(hilb(G,2)));\n'
    script += 'int m;for(m=1;m<=size(G);m++){print("LEAD="+string(leadexp(G[m])));}\n'
    script += 'print("VERTEX_BOUND_PASS");quit;\n'
    with tempfile.TemporaryDirectory(prefix='poisson-gr25-vertex-') as temporary:
        source = Path(temporary)/'vertex.sing'
        source.write_text(script)
        run = subprocess.run([singular,'-q',str(source)],capture_output=True,text=True,check=True)
    output = run.stdout+'\n'+run.stderr
    assert 'VERTEX_BOUND_PASS' in output
    assert not any(s in output.lower() for s in ('error', 'undefined', 'cannot', '?'))
    def integer(prefix):
        return int(next(line[len(prefix):] for line in output.splitlines() if line.startswith(prefix)))
    exponents = [tuple(map(int,line[5:].replace(' ','').split(',')))
                 for line in output.splitlines() if line.startswith('LEAD=')]
    hilbert = list(map(int,next(line[5:] for line in output.splitlines() if line.startswith('HILB=')).replace(' ','').split(',')))
    while hilbert and hilbert[-1] == 0:
        hilbert.pop()
    assert (integer('DIM='),integer('DEG='),integer('SIZE=')) == (4,6,177)
    assert len(exponents) == 177 and all(len(v) == 15 for v in exponents)
    assert hilbert == [1,11,25,-59,27,4,-3] and sum(hilbert) == 6
    return {'field':'Q','term_order':'degree reverse lexicographic, u0>...>u14',
            'standard_basis_size':177,'dimension':4,'degree':6,
            'reduced_Hilbert_numerator':hilbert,'Hilbert_denominator_power':4,
            'leading_exponents_sha256':digest(sorted(exponents)),
            'independent_monomial_dimension_and_degree_check':monomial_certificate(exponents),
            'success_marker_and_absence_of_errors_checked':True}


def identify_curve():
    source = json.loads((ROOT/'certificates/fivefold_radical_direction.json').read_text())
    old = json.loads((ROOT/'certificates/fivefold_cubic_thickness.json').read_text())
    rho = {i:Q(c) for i,c in source['rho']}
    assert vertex_coordinates(Q(4))[:22] == [2*rho.get(i,Q(0)) for i in range(22)]
    E,weights,base,derivative,N1,N2 = C.local_basis()
    curve = [{i:Q(c) for i,c in row} for row in source['polynomial_Poisson_curve_Euler_coefficients']]
    points = []
    for k in (Q(2),Q(4)):
        p = vertex_coordinates(k)
        tensor,imaginary = L.reconstruct_point([(v,Q(0)) for v in p],E,weights,base[0],derivative,N1,N2)
        assert not any(imaginary)
        row = {}
        for degree,piece in enumerate(curve):
            C.L.accumulate(row,piece,(k/2)**degree)
        assert tensor == C.V.combine(row,E)
        assert not any(C.P.linearized(tensor,tensor))
        points.append({'k':str(k),'curve_parameter':str(k/2),'Euler_coefficients':A.encode(row)})
    g = S.Matrix(old['rho_conjugating_matrix'])
    omega = S.zeros(5)
    omega[0,3] = omega[1,4] = 1
    omega[3,0] = omega[4,1] = -1
    assert g.T*omega*g == omega and g.det() == 1
    p1 = {i:S.Rational(c) for i,c in points[0]['Euler_coefficients']}
    canonical = A.C.family(S.Rational(1,2))
    A.equal(A.pullback(g,p1,S.Integer(1)),canonical)
    return {'identity':'vertex(k)=rho_curve(k/2)',
            'normal_coordinate_identity_checked':True,
            'curve_points_reconstructed_from_all_126_Euler_directions':points,
            'conjugating_matrix_at_k_2':[[str(a) for a in row] for row in g.tolist()],
            'conjugation_to_q_half_checked_on_all_126_coefficients':True,
            'extension_to_all_nonzero_k':'positive weight scaling; parameter k/2'}


def compute(singular):
    model,ctx,equations = M.reconstruct()
    assert model == json.loads(M.CERTIFICATE.read_text())
    local,basis = quadratic_model(equations)
    return {'version':'v0.38','date':'2026-12-08',
            'source_positive_model_sha256':sha256(M.CERTIFICATE.read_bytes()).hexdigest(),
            'all_127_equations_reconstructed_and_source_compared':True,
            'local_quadratic_model':local, 'rational_Groebner_upper_bound':groebner_bound(singular,basis),
            'vertex_curve_identification':identify_curve(),
            'manuscript_geometric_lower_bounds_required':['D_L multiplicity 1','D_V multiplicity 4',
                'fixed-evaluation fibre of C^K_17 has positive slice dimension at least 4'],
            'whole_tangent_cone_equality_not_claimed':True,
            'smaller_branches_and_embedded_structure_not_excluded':True}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular') or 'Singular')
    args = parser.parse_args()
    start = time.monotonic()
    result = compute(args.singular)
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: nonzero L/V vertex, full tangent 15 and quadratic dimension 4 / degree 6 (%.2fs).'
          %(time.monotonic()-start))


if __name__ == '__main__':
    main()
