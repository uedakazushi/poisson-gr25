#!/usr/bin/env python3
"""An actual Poisson degeneration containing the whole seventh orbit.

The curve is constructed inside the rational fourteen-dimensional chart
of verify_ga3_fixed_chart, then conjugated by d(t)n.  Its apparent poles
at zero cancel in every B coefficient.  The two-parameter family has
common denominator (r-280)^2(t+1225)(t+2450) and t-degree five numerator.
Its special value at t=0 is q+r(q_30-q).  Its full global Jacobi identity
is checked over Q[r,t], independently of the fourteen fixed equations.

This proves that the entire line, hence the whole seventh orbit closure,
belongs to C_(26,Ga^3).  The proof uses the actual parameterized family,
not just membership of q_30.  It does not classify every local component.
No exploration pickle or numerical computation is used.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

import sympy as S
from sympy.polys.domains import QQ
import polyvectors as P
import verify_ga3_fixed_chart as C
import verify_mixed_pj_seventh_local as L
from verify_mixed_pj_seventh_probe import ADDITIONS
from verify_mixed_branch_a import conjugate_B, from_B
from verify_borel_reduction import BWEIGHTS

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'ga3_seventh_degeneration.json'


def curve_parameters(t, r=S.Integer(1)):
    """Use the chart with x_10 replacing x_23 among the free variables."""
    x = [S.Integer(0) for _ in range(24)]
    x[0] = -686*r*t*(49*(r-84)*t-2*(r-280))/(r-280)**2
    x[5] = -r*(t**3+61250)/(625*t**3)
    x[6] = (980-r*(r+308)*t/(r-280)
            -r*(r**2-35295260*r+2964833200)*t**2/(2450*(r-280)**2))
    x[8] = ((11765180-r)*t-2450*r)/(196*t)
    x[9] = r*(t**3+75*t**2+50*t+122500)/(25*t**3)
    x[10] = -50*r*(t+1225)/t**3
    x[13] = S.Integer(-625)
    x[14] = S.Integer(-350)
    x[16] = ((r-11765180)*t+2450*(280-r))/(1715000*t)
    x[17] = S.Integer(-175)
    x[18] = -((r-11765180)*t+2450*(560-r))/(68600*t)
    x[20] = S.Integer(700)
    x[21] = S.Integer(-175)
    x[22] = 175*r/t**3
    r = x[17]-x[20]
    s = x[17]+2*x[20]+2*x[21]
    x11 = x[6]-r*s/x[13]
    x12 = (x[0]*x[13]/s-3*x[6]+2*r*s/x[13])/2
    beta = x11+3*x12+x[6]
    x[23] = S.cancel(beta*x[22]/(3*x[10]))
    y, denominators = C.chart(x)
    y = [S.cancel(c) for c in y]
    assert S.cancel(y[10]-x[10]) == 0
    return x, y, [S.cancel(c) for c in denominators]


def encode_polynomial(expression, *variables):
    polynomial = S.Poly(expression,*variables,domain=S.QQ)
    encoded = [[list(degree),str(coefficient)]
               for degree,coefficient in polynomial.terms()]
    recovered = sum(S.Rational(coefficient)*S.prod(
                        v**d for v,d in zip(variables,degree))
                    for degree,coefficient in encoded)
    assert S.expand(recovered-expression) == 0
    return encoded


def encode_rational(expression, *variables):
    numerator, denominator = S.fraction(S.cancel(expression))
    result = [encode_polynomial(numerator,*variables),
              encode_polynomial(denominator,*variables)]
    return result


def compute():
    r,t = S.symbols('r t')
    free, x, denominators = curve_parameters(t,r)
    assert all(S.cancel(e) == 0 for e in C.equations(x))
    expected_denominators = [-625,875,
        -r*t*(t+2450)/(840*(t+1225)), -125*r*t*(t+2450)/98]
    assert all(S.cancel(a-b) == 0
               for a,b in zip(denominators,expected_denominators))

    # Express the constant unipotent conjugation in the homogeneous
    # canonical B basis.  The diagonal action is then scalar on each row.
    coordinates = L.Span()
    for i,b in enumerate(P.B):
        coordinates.add(P.sparse_column(b),i)
    assert len(coordinates) == 252
    n = [[F(i==j) for j in range(5)] for i in range(5)]
    ni = [row[:] for row in n]
    n[0][2],n[3][4] = F(14),F(-25)
    ni[0][2],ni[3][4] = F(-14),F(25)
    columns = []
    for row in C.ROWS:
        v = conjugate_B(row,n,ni)
        remainder,column = coordinates.solve(P.sparse_column(v))
        assert not remainder
        columns.append(column)
    weights = {i:sum(a*b for a,b in zip(weight,[0,0,1,-1,0]))
               for i,weight in enumerate(BWEIGHTS)}
    curve = {}
    for i in set().union(*columns):
        value = S.cancel(t**weights[i]*sum(
            S.Rational(row.get(i,0))*x[j]
            for j,row in enumerate(columns)))
        if value:
            curve[i] = value
    assert len(curve) == 44

    denominator = (r-280)**2*(t+1225)*(t+2450)
    ring = QQ.poly_ring('r','t')
    rr,tt = ring.gens
    numerator_rows = {i:ring.from_sympy(S.cancel(value*denominator))
                      for i,value in curve.items()}
    assert all(ring.from_sympy(ring.to_sympy(value)) == value
               for value in numerator_rows.values())
    assert max(power[1] for value in numerator_rows.values()
               for power in value) == 5
    assert denominator.subs({r:0,t:0}) == 235298000000

    numerator = [{} for _ in P.pairs]
    for i,value in numerator_rows.items():
        for j,polynomial in enumerate(P.B[i]):
            for monomial,coefficient in polynomial.items():
                numerator[j][monomial] = (numerator[j].get(monomial,ring.zero)
                                           +value*coefficient)
    numerator = [{m:c for m,c in row.items() if c} for row in numerator]
    base = L.source_point()
    target_line = P.badd(base,from_B(ADDITIONS),rr)
    constant = [{m:sum(c*rr**power[0] for power,c in value.items()
                      if power[1] == 0)
                 for m,value in row.items()} for row in numerator]
    constant = [{m:c for m,c in row.items() if c} for row in constant]
    denominator_at_zero = ring.from_sympy(denominator.subs(t,0))
    assert not any(P.badd(constant,target_line,-denominator_at_zero))

    # Independently check the full global Schouten bracket after clearing
    # the common denominator, not only its fourteen fixed-space rows.
    assert not any(P.linearized(numerator,numerator))

    # Record the stabilizer degeneration that guided the construction.
    d = S.diag(1,1,t,1/t,1)
    gn = d*S.Matrix(n)
    def unit(i,j):
        result = S.zeros(5)
        result[i,j] = 1
        return result
    assert gn*unit(0,4)*gn.inv() == unit(0,4)
    assert gn*unit(1,4)*gn.inv() == unit(1,4)
    image = gn*unit(2,3)*gn.inv()
    assert image == (t**2*unit(2,3)+14*t*unit(0,3)
                     +25*t*unit(2,4)+350*unit(0,4))

    encoded_rows = [[i,encode_polynomial(ring.to_sympy(value),r,t)]
                    for i,value in sorted(numerator_rows.items())]
    digest = sha256(json.dumps(encoded_rows,separators=(',',':')).encode()).hexdigest()
    selected = sorted(set(C.FREE)-{23}|{10})
    return {
        'schema_version':1,
        'field':'Q(r,t)',
        'component':'C_(26,Ga^3)',
        'target':'q+r(q_30-q)',
        'diagonal_cocharacter':[0,0,1,-1,0],
        'constant_conjugation_matrix':[[str(c) for c in row] for row in n],
        'free_coordinates':[[i,encode_rational(free[i],r,t)] for i in selected],
        'chart_denominators':[encode_rational(c,r,t) for c in denominators],
        'fixed_space_Jacobi_equations_zero':14,
        'curve_B_support_size':44,
        'common_denominator':encode_polynomial(denominator,r,t),
        'denominator_at_origin':235298000000,
        'numerator_degree_in_t':5,
        'numerator_degree_in_r':max(power[0] for value in numerator_rows.values()
                                    for power in value),
        'big_cell_numerator_monomial_count':sum(len(v) for row in numerator
                                               for v in row.values()),
        'numerator_B_coefficients_sha256':digest,
        'full_Jacobi_over_Q_r_t_zero':True,
        'special_value_equals_whole_Poisson_line':True,
        'stabilizer_degeneration_verified':True,
        'q30_local_dimension_lower_bound':26,
        'q_base_local_dimension_lower_bound':26,
        'whole_seventh_orbit_closure_membership_claimed':True,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: full Q[r,t] Poisson degeneration; seventh orbit closure in C_(26,Ga^3)')
