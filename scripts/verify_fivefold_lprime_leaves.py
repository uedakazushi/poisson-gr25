#!/usr/bin/env python3
"""A rational product chart and complete rational centre on the dense Lprime orbit.

Reconstruct the canonical 126-direction tensor from the stabilizer verifier,
check every affine bracket and both inverse coordinate maps, and identify a
product of two symplectic algebraic tori with a one-dimensional zero factor.
Completeness of the centre, connected leaves, and absence of rational Darboux
pairs use the manuscript arguments, not a finite-degree search for functions.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_lprime_stabilizers as G
import verify_fivefold_constant_strata as C
import verify_fivefold_rho_leaves as R

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_lprime_leaves.json'


def zero(value):
    return S.cancel(value) == 0


def encode(matrix):
    return [[str(S.factor(v)) for v in row] for row in matrix.tolist()]


def compute():
    basis, _, _, _ = C.chart_model()
    a, b, c, d, e = old = S.symbols('a b c d e')
    A, B, Cc, D, E = middle = S.symbols('A B C D E')
    # Constant nonzero rescaling preserves centres and leaves.  Its value is
    # recorded explicitly because the log Poisson coefficients depend on it.
    row = {i: S.sympify(v)/8 for i, v in G.canonical_row().items()}
    original = R.chart_matrix(row, basis, old)
    coordinates = S.Matrix([a/25, b/5, c, d/5, e-2*a/25])
    inverse = {a: 25*A, b: 5*B, c: Cc, d: 5*D, e: E+2*A}
    assert all(zero(x.subs(inverse, simultaneous=True)-y)
               for x, y in zip(coordinates, middle))
    forward = dict(zip(middle, coordinates))
    assert all(zero(inverse[x].subs(forward, simultaneous=True)-x) for x in old)
    jac = coordinates.jacobian(old)
    matrix = (jac*original*jac.T).applyfunc(
        lambda x: S.factor(x.subs(inverse, simultaneous=True)))
    expected = S.zeros(5)
    F = A*E+Cc
    for i, j, value in [
            (0, 1, -A*B), (0, 3, -A*D), (0, 4, -2*F),
            (1, 2, B*Cc), (1, 3, F), (2, 3, Cc*D-4*A*B),
            (3, 4, -4*B-2*D*E)]:
        expected[i, j], expected[j, i] = value, -value
    assert all(zero(x) for x in matrix-expected)

    h, bb, ff, vv, uu = target = S.symbols('h beta phi nu upsilon')
    V = A*B**2/F
    U = B*D-F
    H = (Cc*F-B*Cc*D+2*A*B**2)/F
    rational = S.Matrix([H, B, F, V, U])
    rational_inverse = {
        A: vv*ff/bb**2,
        B: bb,
        Cc: ff*(2*vv-h)/uu,
        D: (uu+ff)/bb,
        E: bb**2*(uu-2*vv+h)/(vv*uu),
    }
    assert all(zero(x.subs(rational_inverse, simultaneous=True)-y)
               for x, y in zip(rational, target))
    rational_forward = dict(zip(target, rational))
    assert all(zero(rational_inverse[x].subs(rational_forward, simultaneous=True)-x)
               for x in middle)
    jj = rational.jacobian(middle)
    transformed = (jj*matrix*jj.T).applyfunc(S.factor)
    log_matrix = S.zeros(5)
    log_matrix[1, 2], log_matrix[2, 1] = B*F, -B*F
    log_matrix[3, 4], log_matrix[4, 3] = -2*V*U, 2*V*U
    assert all(zero(x) for x in transformed-log_matrix)
    assert all(zero(x) for x in matrix*S.Matrix([S.diff(H, x) for x in middle]))
    constant_log_matrix = S.Matrix([[0, 1, 0, 0], [-1, 0, 0, 0],
                                    [0, 0, 0, -2], [0, 0, 2, 0]])
    assert constant_log_matrix.det() == 4
    assert not zero(jj.det())

    sources = [Path(__file__), Path(G.__file__), Path(C.__file__), Path(R.__file__)]
    return {
        'date': '2026-12-08', 'version': 'v0.41', 'field': 'Q',
        'direct_source_sha256': {
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in sources},
        'canonical_tensor_scalar': '1/8',
        'middle_coordinates_A_B_C_D_E': list(map(str, coordinates)),
        'middle_inverse': {str(x): str(v) for x, v in inverse.items()},
        'middle_Poisson_matrix': encode(matrix),
        'product_coordinates_h_beta_phi_nu_upsilon': list(map(str, rational)),
        'product_inverse': {str(x): str(v) for x, v in rational_inverse.items()},
        'domain': 'A*B*(A*E+C)*(B*D-A*E-C) != 0',
        'target': 'A1_h x Gm4_(beta,phi,nu,upsilon)',
        'both_inverse_maps_verified': True,
        'all_ten_coordinate_brackets_verified': True,
        'Casimir_checked_in_all_five_directions': True,
        'constant_log_Poisson_matrix': encode(constant_log_matrix),
        'log_matrix_determinant': '4',
        'full_rational_centre': 'C(h)',
        'open_leaves': 'each fibre of h is one connected symplectic Gm4',
        'rational_Darboux_pair': 'none, by iterated Laurent constant-term trace',
        'centre_and_Darboux_completeness_use_manuscript_proofs': True,
        'scope': 'entire dense H orbit of the Lprime component',
        'projective_boundary_leaves_not_classified': True,
        'formal_proof_assistant_not_used': True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: Lprime rational product chart, full centre, torus leaves and Darboux obstruction identities.')
