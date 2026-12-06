#!/usr/bin/env python3
"""All lower corrections to the L3 and T3 quadratic rank-two types.

The complete 16-dimensional linear and 6-dimensional constant spaces are
retained.  Exact minors of polynomial matrices, followed by checks at every
root of those minors, prove uniform exhaustiveness in the T3 parameter.
Each fixed-leading-coefficient fiber is a reduced affine space.  No claim
about all Poisson components is inferred from these restricted fibers.
"""
from argparse import ArgumentParser
from pathlib import Path
import json

from flint import fmpq as Q
import sympy as S
import verify_fourfold_residual as V

F, L, P = V.F, V.L, V.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fourfold_lt_corrections.json'
LINEAR_INDICES = [10, 17, 19, 20, 25, 32, 34, 35,
                  39, 40, 41, 43, 48, 50, 51, 52]
CONSTANT_INDICES = [42, 44, 45, 53, 54, 55]
LINEAR_PIVOT_ROWS = [0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 12, 14]
LINEAR_PIVOT_COLUMNS = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 14]
CONSTANT_PIVOT_ROWS = [0, 1, 2, 3, 5, 7]


def scalar(value):
    return S.Rational(str(value))


def conditions(q, b):
    """Mixed Jacobi and Pfaffian coefficient column."""
    result = {('j', j, m): a for (j, m), a in
              P.sparse_column(P.linearized(q, b)).items()}
    result.update({('p', 0, m): a for m, a in V.pfaffian(q, b).items()})
    return result


def matrix(columns):
    rows = sorted(set().union(*(set(column) for column in columns)))
    return rows, S.Matrix([[S.expand(column.get(row, 0)) for column in columns]
                           for row in rows])


def normal_data(q, basis, fields, expected_extra, expected_translation_rank):
    """Check all lower directions, not just the affine Lie ansatz."""
    assert not any(P.linearized(q, q)) and not V.pfaffian(q)
    linear_map = L.Span()
    for i in LINEAR_INDICES:
        linear_map.add(conditions(q, basis[i]), i)
    kernel = [F.linear_combination(basis, row) for row in linear_map.relations]
    translations = [P.lie_derivative(field, q) for field in fields[:4]]
    translation_span = L.Span()
    for i, b in enumerate(translations):
        translation_span.add(P.sparse_column(b), i)
        assert not conditions(q, b)
    translation_rank = len(translation_span)
    assert translation_rank == expected_translation_rank
    for j, row in enumerate(expected_extra):
        gamma = F.linear_combination(basis, row)
        assert not conditions(q, gamma)
        assert translation_span.add(P.sparse_column(gamma), 4+j)[0]
        assert not any(P.linearized(gamma, gamma))
        assert not V.pfaffian(gamma)
    assert len(translation_span) == len(kernel)
    assert all(not translation_span.solve(P.sparse_column(b))[0] for b in kernel)

    constant_map = L.Span()
    for i in CONSTANT_INDICES:
        constant_map.add(conditions(q, basis[i]), i)
    assert len(constant_map) == 6

    # Consequently, after translation to q + sum(s_i gamma_i) + beta_0,
    # the next homogeneous equations force beta_0=0 scheme-theoretically.
    # There is at most one gamma in the displayed fibers, and all its
    # self/mixed equations above vanish identically.
    return {
        'linear_condition_rank': len(linear_map),
        'linear_kernel_dimension': len(kernel),
        'translation_rank': translation_rank,
        'independent_translation_indices': translation_span.selected[:translation_rank],
        'extra_linear_Euler_coordinates': [F.encode(row) for row in expected_extra],
        'constant_condition_rank': len(constant_map),
        'fiber_is_reduced_affine_space': True,
        'fiber_dimension': len(kernel),
    }


def polynomial_uniformity(basis, fields):
    r = S.Symbol('r')
    q = P.badd(P.wedge(fields[4], fields[6]),
               P.wedge(fields[4], fields[7]), r)
    assert all(S.expand(a) == 0 for row in P.linearized(q, q) for a in row.values())
    assert all(S.expand(a) == 0 for a in V.pfaffian(q).values())
    _, M1 = matrix([conditions(q, basis[i]) for i in LINEAR_INDICES])
    _, M0 = matrix([conditions(q, basis[i]) for i in CONSTANT_INDICES])
    translations = [P.lie_derivative(field, q) for field in fields[:4]]
    assert all(S.expand(a) == 0 for b in translations for a in conditions(q, b).values())
    _, MT = matrix([P.sparse_column(b) for b in translations])
    assert M1.shape == (44, 16) and M0.shape == (21, 6) and MT.shape == (15, 4)
    d1 = S.factor(M1[LINEAR_PIVOT_ROWS, LINEAR_PIVOT_COLUMNS].det())
    d0 = S.factor(M0[CONSTANT_PIVOT_ROWS, :].det())
    dt = S.factor(MT[[0, 1, 2, 6], :].det())
    assert S.expand(d1 + 8640000*r**2*(r-1)*(3*r+1)*(5*r-1)*(5*r+1)
                    *(5*r+3)**2*(5*r+7)*(10*r-1)**2*(15*r+1)) == 0
    assert S.expand(d0 + 480*r*(5*r+2)*(5*r+3)**2*(15*r+1)**2) == 0
    assert S.expand(dt + 24*(5*r+1)*(5*r+3)**3) == 0
    roots = sorted(set(S.roots(d1, r)) | set(S.roots(d0, r)) | set(S.roots(dt, r)))
    assert roots == [S.Rational(-7,5), S.Rational(-3,5), S.Rational(-2,5),
                     S.Rational(-1,3), S.Rational(-1,5), S.Rational(-1,15),
                     0, S.Rational(1,10), S.Rational(1,5), 1]
    checks = {}
    for root in roots:
        value = Q(int(S.numer(root)), int(S.denom(root)))
        point = P.badd(P.wedge(fields[4], fields[6]),
                       P.wedge(fields[4], fields[7]), value)
        extra = [{50: Q(1)}] if root == -S.Rational(3,5) else \
                [{41: Q(1), 17: Q(-1,3)}] if root == 1 else []
        checks[str(root)] = normal_data(point, basis, fields, extra,
                                        3 if root == -S.Rational(3,5) else 4)

    # On the complement of these explicitly checked roots, M1 has rank
    # at least 12, while the four independent translation columns lie in
    # its kernel.  Thus its rank is exactly 12 there.  M0 is injective.
    return {
        'parameter': 'q_r=e wedge (h+r z)',
        'linear_matrix_shape': list(M1.shape),
        'constant_matrix_shape': list(M0.shape),
        'translation_matrix_shape': list(MT.shape),
        'linear_minor_rows': LINEAR_PIVOT_ROWS,
        'linear_minor_columns': LINEAR_PIVOT_COLUMNS,
        'linear_minor': str(d1),
        'constant_minor_rows': CONSTANT_PIVOT_ROWS,
        'constant_minor': str(d0),
        'translation_minor_rows': [0, 1, 2, 6],
        'translation_minor': str(dt),
        'all_minor_roots_checked': checks,
        'generic_linear_condition_rank': 12,
        'generic_translation_rank': 4,
        'generic_constant_condition_rank': 6,
        'genuine_rank_jump_parameters': ['1'],
        'genuine_translation_rank_drop_parameters': ['-3/5'],
    }


def compute():
    basis, coordinates, fields = F.model()
    degree = [max(sum(m) for p in b for m in p) for b in basis]
    assert [i for i, d in enumerate(degree) if d == 1] == LINEAR_INDICES
    assert [i for i, d in enumerate(degree) if d == 0] == CONSTANT_INDICES
    h_z = P.wedge(fields[6], fields[7])
    e_z = P.wedge(fields[4], fields[7])
    L3 = {
        'semisimple_h_wedge_z': normal_data(h_z, basis, fields, [], 4),
        'nilpotent_e_wedge_z': normal_data(e_z, basis, fields, [], 4),
    }
    gamma_minus = F.linear_combination(basis, {50: Q(1)})
    gamma_plus = F.linear_combination(basis, {41: Q(1), 17: Q(-1,3)})
    assert gamma_minus == P.wedge(fields[0], fields[4])
    assert gamma_plus == P.badd(F.zero(), P.wedge(fields[3],
                           [P.add(a,b) for a,b in zip(fields[6],fields[7])]), Q(-1,6))
    return {
        'date': '2026-12-07', 'version': 'v0.18', 'field': 'Q and Q(r)',
        'linear_Euler_indices': LINEAR_INDICES,
        'constant_Euler_indices': CONSTANT_INDICES,
        'L3': L3,
        'T3': polynomial_uniformity(basis, fields),
        'exceptional_normal_forms': {
            '-3/5': 'e wedge (h-3*z/5-s*partial_a)',
            '1': '(e-s*partial_d/6) wedge (h+z)',
        },
        'fiber_scope': 'fixed nonzero L3/T3 highest quadratic term; degrees at most two',
        'whole_Poisson_component_exhaustiveness': False,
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
    print('PASS: all L3/T3 lower corrections; exactly two resonance parameters; reduced affine fibers.')
