#!/usr/bin/env python3
"""A second 25-dimensional component of generic Poisson rank four.

All Jacobi/Pfaffian identities and ranks are checked over Q.  The local
dimension bound uses an explicit, set-theoretically exhaustive elimination
on x5*x11 != 0, with two rational graphs of dimension five.  Thus no CAS
or recovered ideal-membership certificates are needed for verification.
The manuscript supplies the tangent-cone and normalizer arguments.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from math import lcm
import json

import polyvectors as P
from verify_pure_twenty import open_orbit_point, exact_rank_certificate
from verify_nilpotent_component import from_B, obstruction_projection, quadratic_obstructions
from verify_rank_four_twenty_five import INPUTS, joint_family, jacobi_joint, pfaffian_joint

CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'nonlinear_rank_four.json'
WEIGHTS = (-1, 0, 0, 1, 0, 1)


def zero():
    return [{} for _ in P.pairs]


def e(i, j):
    return P.vf(i-1, j-1)


def vadd(v, w, c=1):
    return [P.add(a, b, c) for a, b in zip(v, w)]


def h(i):
    return vadd(e(i, i), e(5, 5), -1)


def wed(i, j, k, l):
    return P.wedge(e(i, j), e(k, l))


def weight_part(v, degree):
    return [{m: c for m, c in p.items()
             if WEIGHTS[i]+WEIGHTS[j]-sum(a*b for a, b in zip(WEIGHTS, m)) == degree}
            for p, (i, j) in zip(v, P.pairs)]


def family():
    q = open_orbit_point()
    n = {5: P.wedge(e(1, 2), vadd(vadd(h(3), h(1), -4), h(2), 2)),
         11: P.wedge(e(5, 3), vadd(h(1), h(2))),
         12: wed(1, 2, 4, 2),
         13: P.badd(wed(1, 2, 5, 2), wed(1, 2, 4, 3), -1),
         14: wed(1, 2, 5, 3),
         16: P.badd(wed(4, 2, 5, 3), wed(1, 3, 5, 3), -1),
         17: wed(4, 3, 5, 3)}
    for ijkl in [(1, 3, 5, 1), (2, 3, 5, 2), (4, 3, 5, 4)]:
        n[11] = P.badd(n[11], wed(*ijkl), 2)
    terms = {}

    def record(mon, v, coefficient, multiply_denominator=True):
        mon = tuple(sorted(mon))
        terms[mon] = P.badd(terms.get(mon, zero()), v, coefficient)
        if multiply_denominator:
            mon = tuple(sorted(mon+(0,)))
            terms[mon] = P.badd(terms.get(mon, zero()), v, 5*coefficient)

    # Numerator 2(1+5a) P(a,b,c,d,t), parameters in this order.
    for mon, v, c in [((), q, 2), ((0,), n[5], 2), ((0, 4), n[11], 2),
                     ((1,), n[12], 4), ((2,), n[13], 2), ((3,), n[14], 2),
                     ((1, 4), n[16], -2), ((2, 4), n[17], 4),
                     ((0, 2, 4, 4), n[17], 10), ((0, 2, 4), wed(1, 2, 4, 3), -5)]:
        record(mon, v, c)
    record((0, 1, 4), wed(1, 3, 5, 3), -10, False)
    return q, n, terms, joint_family(zero(), terms)


def specialize(joint, values):
    out = []
    for p in joint:
        result = {}
        for mon, coefficient in p.items():
            for value, power in zip(values, mon[:5]):
                coefficient *= value**power
            m = mon[5:]
            result[m] = result.get(m, 0)+coefficient
        out.append({m: c for m, c in result.items() if c})
    return out


def rank_certificate(vectors):
    columns = []
    for v in vectors:
        column = P.sparse_column(v)
        denominator = lcm(*(Q(c).denominator for c in column.values()))
        columns.append({row: int(Q(c)*denominator) for row, c in column.items()})
    return exact_rank_certificate(columns)


def local_dimension_bound(quadrics):
    """Check every polynomial used by the two-graph elimination proof."""
    def restricted(i, zeros):
        return {m: c for m, c in quadrics[i].items() if not set(m)&zeros}

    # Vanishing of f20 and f21 forces x2=x3=0 over C (set-theoretically).
    assert quadrics[20] == {(2, 2): 4, (2, 3): -20, (3, 3): 25}
    assert quadrics[21] == {(2, 3): 2, (3, 3): 5}
    z = {2, 3}
    assert restricted(28, z) == {(10, 11): -4}
    assert restricted(32, z) == {(9, 11): 2}
    z.update({9, 10})
    assert restricted(24, z) == {(5, 7): 2, (5, 8): -12}
    assert restricted(31, z) == {(5, 7): -2, (5, 8): 2}
    z.update({7, 8})
    assert restricted(36, z) == {(5, 15): 3}
    z.add(15)
    residual = [restricted(i, z) for i in range(40)]
    residual = [p for p in residual if p]
    expected = [
        {(0, 6): 1, (1, 5): -1},
        {(0, 11): 1, (1, 4): 1},
        {(0, 16): 1, (1, 13): 2, (4, 6): -1},
        {(0, 17): 1, (4, 11): -1},
        {(1, 12): 3, (5, 6): 3},
        {(1, 13): 3, (4, 6): -3},
        {(5, 16): 2, (6, 13): 1, (11, 12): 1},
        {(4, 16): 1, (5, 17): 1, (11, 13): -2}]
    assert residual == expected

    # Substitute Laurent monomial rational graphs into all 40 original
    # equations; the necessity of these graphs is written in the proof.
    def monomial(coefficient=1, **powers):
        exponent = [0]*18
        for name, power in powers.items():
            exponent[int(name[1:])] = power
        return Q(coefficient), tuple(exponent)

    graph_a = {i: monomial(**{'x'+str(i): 1}) for i in (5, 11, 12, 13, 14)}
    graph_a[16] = monomial(Q(-1, 2), x11=1, x12=1, x5=-1)
    graph_a[17] = monomial(2, x11=1, x13=1, x5=-1)
    graph_b = {i: monomial(**{'x'+str(i): 1}) for i in (0, 4, 5, 11, 14)}
    for i, value in {
        1: monomial(-1, x0=1, x11=1, x4=-1),
        6: monomial(-1, x5=1, x11=1, x4=-1),
        12: monomial(-1, x5=2, x0=-1),
        13: monomial(1, x4=1, x5=1, x0=-1),
        16: monomial(1, x5=1, x11=1, x0=-1),
        17: monomial(1, x4=1, x11=1, x0=-1)}.items():
        graph_b[i] = value
    for graph in (graph_a, graph_b):
        for polynomial in quadrics:
            total = {}
            for mon, c in polynomial.items():
                exponent = [0]*18
                for variable in mon:
                    if variable not in graph:
                        c = 0
                        break
                    factor, powers = graph[variable]
                    c *= factor
                    exponent = [a+b for a, b in zip(exponent, powers)]
                m = tuple(exponent)
                total[m] = total.get(m, 0)+c
            assert not any(total.values())
    return {'localizer': 'x5*x11', 'dimension': 5,
            'set_theoretically_zero_coordinates': sorted(z),
            'residual_equations': 8,
            'closed_stratum_free_coordinates': [5, 11, 12, 13, 14],
            'open_stratum_free_coordinates': [0, 4, 5, 11, 14],
            'all_original_equations_checked_on_both_graphs': True,
            'scheme_reducedness_claimed': False}


def normalized_old_family(q):
    # Ad(I-a E23) acts by exp(a L_rho(E23)), because rho is anti-homomorphic.
    old = {(): q, **{m: from_B(row) for m, row in INPUTS.items()}}
    normal = {}
    for mon, v in old.items():
        k, c = 0, Q(1)
        while any(v):
            m = tuple(sorted(mon+(0,)*k))
            normal[m] = P.badd(normal.get(m, zero()), v, c)
            k += 1
            c /= k
            v = P.lie_derivative(e(2, 3), v)
            assert k < 10
    normal = {m: v for m, v in normal.items() if any(v)}
    r = P.badd(P.badd(wed(1, 1, 1, 3), wed(5, 3, 5, 4), 2),
               P.wedge(e(1, 2), vadd(e(2, 3), e(5, 4))))
    for mon, v in normal.items():
        assert P.badd(weight_part(v, 1), weight_part(v, 2)) == v
        assert weight_part(v, 1) == (q if mon == () else r if mon == (0,) else zero())
        assert all(not any(P.lie_derivative(z, v)) for z in [e(1, 2), e(5, 3)])
    return normal


def compute():
    q, normals, terms, joint = family()
    assert not any(jacobi_joint(joint))
    assert not pfaffian_joint([[P.entry(joint, i, j) for j in range(6)] for i in range(6)])
    for v in terms.values():
        assert P.badd(weight_part(v, 1), weight_part(v, 2)) == v
        assert all(not any(P.lie_derivative(z, v)) for z in [e(1, 2), e(5, 3)])
    expected_weight_one = joint_family(zero(), {
        (): P.badd(zero(), q, 2),
        (0,): P.badd(P.badd(zero(), q, 10), normals[5], 2),
        (0, 0): P.badd(zero(), normals[5], 10),
        (0, 4): P.badd(zero(), normals[11], 2),
        (0, 0, 4): P.badd(zero(), normals[11], 10)})
    assert joint_family(zero(), {mon: weight_part(v, 1) for mon, v in terms.items()}) == expected_weight_one
    values = [1, 2, 3, 4, 2]
    sample = P.badd(zero(), specialize(joint, values), Q(1, 12))
    orbit = [P.lie_derivative(f, sample) for f in P.vectors]
    orbit_cert = rank_certificate(orbit)
    assert orbit_cert['rank_Q'] == 22
    jacobi_cert = rank_certificate([P.linearized(sample, b) for b in P.B])
    assert jacobi_cert['rank_Q'] == 225
    derivatives = [P.badd(zero(), specialize([P.diff(p, i) for p in joint], values), Q(1, 12))
                   for i in range(5)]
    derivatives[0] = P.badd(derivatives[0], sample, -Q(5, 6))
    family_cert = rank_certificate(orbit+derivatives)
    assert family_cert['rank_Q'] == 25
    indices, point = [0, 1, 2, 4], [1, 0, 0, 1, 2, 3]
    pf = P.pfaffian([[P.evaluate(P.entry(sample, i, j), point) for j in indices] for i in indices])
    assert pf == 456

    witness = json.loads((CERTIFICATE.parent / 'nilpotent_component.json').read_text())['dimension_bound_witness']
    normal_basis = [from_B(row) for row in witness['normal_B_coefficients']]
    assert all(not any(P.linearized(q, n)) for n in normal_basis)
    rank, project = obstruction_projection([P.sparse_column(P.linearized(q, b)) for b in P.B])
    assert rank == 214
    quadrics = quadratic_obstructions(normal_basis, project)
    assert quadrics == [{tuple(m): c for m, c in row} for row in witness['quadratic_obstruction_generators']]
    bound = local_dimension_bound(quadrics)
    oq = [P.lie_derivative(f, q) for f in P.vectors]
    arc, target = zero(), zero()
    for i, c in [(5, 1), (11, 1), (12, 2), (13, 1), (14, 1), (16, -1), (17, 2)]:
        arc = P.badd(arc, normals[i], c)
        target = P.badd(target, normal_basis[i], c)
    assert rank_certificate(oq+[P.badd(arc, target, -1)])['rank_Q'] == 20

    old = normalized_old_family(q)
    old_sample = q
    for mon, v in old.items():
        if not mon:
            continue
        factor = 1
        for i in mon:
            factor *= [1, 2, 3, 4, 5][i]
        old_sample = P.badd(old_sample, v, factor)
    old_orbit = rank_certificate([P.lie_derivative(f, old_sample) for f in P.vectors])
    assert old_orbit['rank_Q'] == 22
    quotient_cert = rank_certificate(
        [weight_part(P.lie_derivative(f, q), 1) for f in [h(1), h(2), h(3), h(4), e(1, 4), e(5, 4)]]
        + [normals[5], normals[11]])
    assert quotient_cert['rank_Q'] == 8
    return {'date': '2026-12-06', 'version': 'v0.6',
            'component_name': 'C_25_4_nonlinear', 'component_dimension': 25,
            'generic_Poisson_rank': 4, 'generic_orbit_dimension': 22,
            'generic_connected_stabilizer': 'G_a^2',
            'all_eleven_variable_Jacobi_coefficients_zero': True,
            'full_family_Pfaffian_identically_zero': True,
            'sample_parameters': values, 'sample_orbit': orbit_cert,
            'sample_Jacobi': jacobi_cert, 'sample_Poisson_tangent_dimension': 27,
            'family_plus_orbit_differential': family_cert,
            'rank_four_witness': {'chart_point': point, 'indices_zero_based': indices, 'pfaffian': int(pf)},
            'local_dimension_bound': bound, 'arc_localizer_value': 1,
            'old_normalized_family_weight_one': 'q+aR',
            'new_family_weight_one': 'q+aN5+atN11',
            'normalizer_quotient_dimension': 6,
            'new_quotient_differential': quotient_cert,
            'old_quotient_saturation_dimension_upper_bound': 7,
            'old_component_generic_orbit_dimension': 22,
            'old_component_generic_connected_stabilizer': 'G_a^2',
            'old_normalized_sample_orbit': old_orbit,
            'global_component_exhaustion_claimed': False}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate', action='store_true')
    args = parser.parse_args()
    result = compute()
    encoded = json.dumps(result, ensure_ascii=False, indent=2)+'\n'
    if args.write_certificate:
        CERTIFICATE.write_text(encoded)
    else:
        assert json.loads(encoded) == json.loads(CERTIFICATE.read_text())
    print('PASS: second 25-dimensional rank-four component; exact two-graph local bound.')
    print('PASS: generic orbit 22 and connected stabilizer G_a^2 for both 25-dimensional families.')
    print('PASS: normalizer quotient separates the two components (dimension 8 versus at most 7).')


if __name__ == '__main__':
    main()
