#!/usr/bin/env python3
"""Full G/H stabilizers of the two new dimension-fourteen components.

2026-12-10 / v0.51. The complete normalizer of each two-dimensional
square-zero Lie pencil is derived from its common kernel. After quotienting
by the known Ga2, three shear parameters remain. All normalizer branches
are retained. Their full Euler action, or a nonzero necessary Euler83
coefficient excluding a branch, proves the finite group assertions.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_qstar_open_fourteen as F

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_fourteen_groups.json'
ORDER = [0, 4, 2, 1, 3]
A = F.O.G.A
a, b, rho = S.symbols('a b rho', nonzero=True)
k, m, n, scalar, zeta = S.symbols('k m n scalar zeta')
T = [S.Matrix([[2, 2], [1, -1]]),
     S.Matrix([[4, 4], [2-S.I, 2+S.I]])]
Z = [S.Matrix([[0, 1], [S.Rational(1, 4), 0]]),
     S.Matrix([[1, -2], [S.Rational(5, 8), -1]])]
GENERATORS = [
    S.Matrix([[0, 0, 0, 0, 2], [0, 0, 0, -2, 0], [0, 0, -1, 0, 0],
              [0, -S.Rational(1, 2), 0, 0, 0], [S.Rational(1, 2), 0, 0, 0, 0]]),
    S.Matrix([[-2, 0, 0, 0, 4], [0, 2, 0, -4, 0], [0, 2, 1, -8, 0],
              [0, S.Rational(3, 4), 0, -2, 0], [-S.Rational(3, 4), 0, 0, 0, 2]])]


def same_matrix(left, right):
    assert all(S.cancel(x) == 0 for x in left-right)


def row(index):
    result = F.symrow(F.curve(index, F.F(1)))
    F.L.accumulate(result, F.symrow(F.LINE_DIRECTIONS[index]), 1)
    return result


def pencil(index):
    matrices = [F.matrix_from_lie(r) for r in F.EXPECTED_KERNELS[index]]
    blocks = [M.extract(ORDER, ORDER) for M in matrices]
    return matrices, [M[:2, 3:5] for M in blocks], blocks[1][2:3, 3:5]


def normalizer(index, swapped):
    """Full Levi/radical part before the two B-pencil equations."""
    _, (SA, SB), tB = pencil(index)
    D = S.Matrix([[0, a], [b, 0]]) if swapped else S.diag(a, b)
    P = (T[index]*D*T[index].inv()).applyfunc(S.factor)
    Q = (P/P.det()).applyfunc(S.factor)
    moved = [(P*X*Q.inv()).applyfunc(S.factor) for X in (SA, SB)]
    coefficients = []
    for X in moved:
        beta = X[0, 1]
        alpha = S.factor(X[0, 0]-beta*SB[0, 0])
        same_matrix(X, alpha*SA+beta*SB)
        coefficients.append((alpha, beta))
    ell = (coefficients[0][1]*tB*Q*SA).applyfunc(S.factor)
    same_matrix(ell*SA*Q.inv(), coefficients[0][1]*tB)
    remaining = ((ell*SB+rho*tB)*Q.inv()-coefficients[1][1]*tB).applyfunc(S.factor)
    equations = [S.cancel(f).as_numer_denom()[0] for f in remaining]
    expected = ([a*rho, a*a] if swapped else [b*rho-a*a]) if index == 0 else (
        [a*rho+S.I*b*b, b*rho-S.I*a*a] if swapped else [a*rho-b*b, b*rho-a*a])
    actual_gb = S.groebner(equations, rho, a, b, extension=S.I)
    expected_gb = S.groebner(expected, rho, a, b, extension=S.I)
    assert list(actual_gb) == list(expected_gb)
    return P, Q, ell, expected


def assemble(P, Q, ell, rr, index, reduce=lambda x: S.factor(x)):
    base = S.eye(5)
    base[:2, :2], base[2, :2], base[2, 2], base[3:5, 3:5] = P, ell, rr, Q
    shear = S.eye(5)
    shear[:2, 3:5], shear[2, 3:5] = k*Z[index], S.Matrix([[m, n]])
    ordered = (base*shear).applyfunc(reduce)
    matrix = S.zeros(5)
    for i in range(5):
        for j in range(5):
            matrix[ORDER[i], ORDER[j]] = ordered[i, j]
    return matrix


def cyclic_reduce(f):
    numerator, denominator = S.cancel(f).as_numer_denom()
    modulus = zeta**3-1
    if denominator.has(zeta):
        numerator *= S.invert(denominator, modulus, zeta)
        denominator = 1
    return S.factor(S.rem(numerator, modulus, zeta)/denominator)


def single_euler_coefficient(matrix, source, rr, index):
    """Independent exterior-minor formula, only the requested target column."""
    target = A.C.FOURS[index]
    section = S.zeros(9, 4)
    for i, ij in enumerate(A.C.SECTION_PAIRS):
        for q, ij_source in enumerate(A.PLUECKER):
            minor = matrix.extract(ij, ij_source).det()
            for j, coefficient in A.COORDINATES[q].items():
                if j in target:
                    section[i, target.index(j)] += coefficient*minor
    return sum(coefficient*section.extract(A.C.FOURS[i], range(4)).det(method='domain-ge')
               for i, coefficient in source.items())/rr**2


def compute():
    omega = S.zeros(5)
    omega[0, 3] = omega[1, 4] = 1
    omega[3, 0] = omega[4, 1] = -1
    E, _, _, lie = F.O.G.C.C.chart_model()
    normal_data = json.loads(F.CERTIFICATE.read_text())
    normalizer_reports, action_reports, group_reports = [], [], []
    for index in range(2):
        source = row(index)
        matrices, (SA, SB), tB = pencil(index)
        # This is the full infinitesimal stabilizer, including the H scalar.
        tensor = F.V.combine({i: F.F(str(c)) for i, c in source.items()}, E)
        gcolumns = [F.P.sparse_column(F.P.lie_derivative(field, tensor)) for field in lie]
        gspan = F.L.Span()
        for j, col in enumerate(gcolumns):
            gspan.add(col, j)
        assert len(gspan) == 13
        assert gspan.relations == [F.rational(r) for r in F.EXPECTED_KERNELS[index]]
        gspan.add(F.P.sparse_column(tensor), 15)
        assert len(gspan) == 14 and len(gspan.relations) == 2
        common_kernel = S.Matrix.vstack(*matrices).nullspace()
        assert S.Matrix.hstack(*common_kernel).columnspace() == [S.eye(5)[:, j] for j in [0, 2, 4]]
        assert S.Matrix.hstack(*matrices).rank() == 3
        assert all(M[:, j] == S.zeros(5, 1) for M in matrices for j in [0, 2, 4])
        assert (SA*Z[index]).trace() == (SB*Z[index]).trace() == 0
        assert (Z[index]*Z[index]).trace() != 0
        assert S.Matrix.hstack(*[S.Matrix(M).reshape(4, 1) for M in (SA, SB, Z[index])]).rank() == 3
        for swapped in [False, True]:
            P, Q, ell, conditions = normalizer(index, swapped)
            normalizer_reports.append({'component': index+1, 'swapped': swapped,
                'P': F.O.G.matrix_encode(P), 'radical_row': F.O.G.matrix_encode(ell),
                'remaining_equations': list(map(str, conditions))})
            if index == 0 and swapped:
                # a is invertible, so the equation a^2=0 excludes this branch.
                continue
            if index == 0:
                rr = a*a/b
                matrix = assemble(P, Q, ell, rr, index)
                output = A.pullback(matrix, source, rr)
                residual = {i: S.factor(scalar*output.get(i, 0)-source.get(i, 0))
                            for i in set(output)|set(source)}
                assert S.cancel(residual[114]-(scalar/b**2-1)) == 0
                assert S.cancel(residual[105]-scalar*(a*a-b*b)/(a*a*b*b)) == 0
                for sign in [1, -1]:
                    reduced = {i: S.factor(f.subs({b: sign*a, scalar: a*a}, simultaneous=True))
                               for i, f in residual.items()}
                    assert S.cancel(reduced[36]-(k+2*m)/8) == 0
                    assert S.cancel(reduced[113]-(k-2*m)/2) == 0
                    assert S.cancel(reduced[46]+(k+n)/4) == 0
                    assert S.cancel(reduced[115].subs({k: 0, m: 0, n: 0})+(a*a-1)/(a*a)) == 0
                    for aa in [1, -1]:
                        subst = {a: aa, b: sign*aa, k: 0, m: 0, n: 0, scalar: 1}
                        assert all(S.cancel(f.subs(subst, simultaneous=True)) == 0 for f in residual.values())
                action_reports.append({'component': 1, 'full_Euler_residuals': A.encode(residual),
                    'forced_conditions': ['lambda=b^2', 'a^2=b^2', 'k=m=n=0', 'a^2=1'],
                    'all_admitted_full126_coefficients_checked': True})
            else:
                # zeta^3=1 parameterizes all three diagonal or exchange branches.
                bb = -zeta*a if swapped else zeta*a
                rr = (-S.I if swapped else S.Integer(1))*a*zeta**2
                pz = P.subs(b, bb).applyfunc(cyclic_reduce)
                qz = Q.subs(b, bb).applyfunc(cyclic_reduce)
                lz = ell.subs(b, bb).applyfunc(cyclic_reduce)
                matrix_z = assemble(pz, qz, lz, rr, index, cyclic_reduce)
                euler83 = cyclic_reduce(single_euler_coefficient(matrix_z, source, rr, 83))
                expected83 = (-S.I if swapped else S.I)*(zeta-1)/a**2
                assert S.cancel(euler83-expected83) == 0
                assert source.get(83, 0) == 0
                # Nonzero lambda therefore forces zeta=1, without discarding a branch.
                matrix = matrix_z.subs(zeta, 1)
                rr = rr.subs(zeta, 1)
                output = A.pullback(matrix, source, rr)
                residual = {i: S.factor(scalar*output.get(i, 0)-source.get(i, 0))
                            for i in set(output)|set(source)}
                assert S.cancel(residual[114]-(scalar/a**2-1)) == 0
                reduced = {i: S.factor(f.subs(scalar, a*a)) for i, f in residual.items()}
                d = int(swapped)
                assert S.cancel(reduced[113]-(k-2*m-4*d/a**2)/2) == 0
                assert S.cancel(reduced[122]-(2*k+n-8*d/a**2)) == 0
                assert S.cancel(reduced[111]-(6*k-4*m+3*n-32*d/a**2)/4) == 0
                shear_solution = {k: 0, m: -2*d/a**2, n: 8*d/a**2}
                sign = -1 if swapped else 1
                assert S.cancel(reduced[115].subs(shear_solution)+(a*a-sign)/(a*a)) == 0
                for aa in ([S.I, -S.I] if swapped else [1, -1]):
                    subst = {a: aa, k: 0, m: 2*d, n: -8*d, scalar: sign}
                    assert all(S.cancel(f.subs(subst, simultaneous=True)) == 0 for f in residual.values())
                action_reports.append({'component': 2, 'swapped': swapped,
                    'all_three_normalizer_branches_matrix': F.O.G.matrix_encode(matrix_z),
                    'relation': 'zeta^3=1', 'necessary_Euler83': str(euler83),
                    'Euler83_forces_zeta_one': True, 'full_Euler_residuals_at_zeta_one': A.encode(residual),
                    'forced_scalar': str(sign), 'forced_a_squared': str(sign),
                    'all_admitted_full126_coefficients_checked': True})

        J = GENERATORS[index]
        multiplier = 1 if index == 0 else -1
        same_matrix(J.T*omega*J, omega)
        same_matrix(J*J, S.eye(5))
        A.equal({i: multiplier*c for i, c in A.pullback(J, source, J.det()).items()}, source)
        same_matrix(J*matrices[0]*J.inv(), matrices[0])
        same_matrix(J*matrices[1]*J.inv(), matrices[1] if index == 0 else
                    S.Rational(3, 8)*matrices[0]-matrices[1])
        normal = {i: S.Rational(c) for i, c in normal_data['components'][index]['normal_Euler_coordinates']}
        normal_tensor = F.V.combine({i: F.F(str(c)) for i, c in normal.items()}, E)
        assert not any(F.P.linearized(tensor, normal_tensor))
        gspan.add(F.P.sparse_column(normal_tensor), 16)
        assert len(gspan) == 15
        moved_normal = {i: F.F(str(multiplier*c)) for i, c in A.pullback(J, normal, J.det()).items()}
        remainder, normal_coordinates = gspan.solve(F.P.sparse_column(F.V.combine(moved_normal, E)))
        assert not remainder and normal_coordinates[16] == 1
        x, y = S.symbols('x y')
        unipotent = S.eye(5)+x*matrices[0]+y*matrices[1]
        A.equal(A.pullback(unipotent, source, S.Integer(1)), source)
        group_reports.append({'component': index+1, 'representative': A.encode(source),
            'G_H_orbit_dimensions': [13, 14], 'identity_stabilizer': 'Ga2',
            'finite_matrix': F.O.G.matrix_encode(J), 'finite_matrix_square': 'I',
            'finite_H_scalar': multiplier,
            'finite_conjugation_on_A_B': ['A', 'B' if index == 0 else '3*A/8-B'],
            'normal_Euler_coordinates': A.encode(normal),
            'finite_H_action_on_one_dimensional_normal_quotient': 1,
            'full_H_normal_representation_is_trivial_uses_no_Ga2_characters': True,
            'full_G_stabilizer': 'Ga2 times mu2' if index == 0 else 'Ga2',
            'full_H_stabilizer': 'Ga2 times mu2' if index == 0 else 'Ga2 semidirect mu2 (reflection)',
            'G_scalar_isomorphism': "s_prime=s" if index == 0 else "s_prime=+s or -s",
            'G_rational_invariant_field': 'C(s)' if index == 0 else 'C(s^2)',
            'H_rational_invariant_field': 'C'})
    dependencies = [Path(__file__), Path(F.__file__), Path(A.__file__), F.CERTIFICATE]
    return {'date': '2026-12-10', 'version': 'v0.51', 'field': 'Q and Q(i); all complex group points',
        'source_sha256': {str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'normalizers': normalizer_reports, 'normalizer_Euler_actions': action_reports,
        'groups': group_reports, 'projective_quotient': 'omega-preserving representatives modulo simultaneous -I',
        'group_exhaustion_uses_manuscript_common_kernel_and_pencil_normalizer_proof': True,
        'boundary_stabilizer_classification_claimed': False,
        'formal_proof_assistant_used': False}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    else:
        assert report == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: complete fourteen-component normalizers, full G/H stabilizers, finite multipliers and scalar classification.')


if __name__ == '__main__':
    main()
