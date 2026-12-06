#!/usr/bin/env python3
"""Full 26-normal quadratic obstruction at the seventh integrated orbit.

The actual bivector is regenerated from the polynomial integrated family.
The full 252-dimensional Jacobi derivative, 18 orbit directions, all 26
normal directions and all 351 quadratic brackets are checked over Q.
The radical of the quadratic obstruction ideal has eight prime branches.
This does NOT assert a decomposition of the full higher-order local scheme.

Only SymPy and python-flint are required. No Singular or scratch input is
used: the radical certificate consists of small exact Groebner reductions,
explicit nilpotent powers, localizations, and prime quadratic ranks.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import gcd, lcm
from pathlib import Path
import json

from flint import fmpq
import sympy as S
import polyvectors as P
import verify_mixed_pj_integrated as J
from verify_bd_components import numeric_rank_witness, rational_kernel
from verify_mixed_fixed_directions import coordinates_in_span
from verify_mixed_branch_a import conjugate_B

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_pj_seventh_local.json'
QROW = {88: -625, 123: 140, 105: -350, 66: 1050, 49: 140, 27: -490, 32: 980, 6: 980, 23: -686, 143: -250, 69: 120050, 68: -280, 152: 700, 57: 980, 47: 490, 155: -175, 131: -175, 154: -175, 110: -175, 85: -245, 84: -245, 83: -245}
CONJUGATOR = [['0', '0', '1', '0', '0'], ['0', '0', '0', '1', '0'], ['0', '0', '0', '0', '1'], ['1', '0', '-1/2', '7/2', '0'], ['0', '1', '0', '0', '-7/5']]
INVERSE = [['1/2', '-7/2', '0', '1', '0'], ['0', '0', '7/5', '0', '1'], ['1', '0', '0', '0', '0'], ['0', '1', '0', '0', '0'], ['0', '0', '1', '0', '0']]
CENTERS = [{(0,1):-5,(0,4):7,(2,1):-10,(2,4):14},
           {(0,1):35,(0,4):-49,(3,1):-10,(3,4):14}]
LIE = [{(0,4):1}, {(1,2):1}, {(1,4):1}, {(1,3):1}, {(2,3):1},
       {(0,2):14,(3,4):-25}, {(0,3):14,(2,4):25}]
SOCLE = [{1:1},{4:1},{8:1},{11:1,7:-50}]
LINEAR_SEVEN = [1,2,6,7,8,11,13]


def accumulate(target, source, scalar):
    for index, coefficient in source.items():
        value = target.get(index, 0)+scalar*coefficient
        if value:
            target[index] = value
        elif index in target:
            del target[index]


class Span:
    """Exact sparse elimination, retaining preimages of image pivots."""
    def __init__(self):
        self.pivots, self.selected, self.relations = {}, [], []

    def add(self, column, index):
        vector = {r:(fmpq(c.numerator,c.denominator) if isinstance(c,F) else fmpq(c)) for r,c in column.items() if c}
        lift = {index:fmpq(1)}
        while vector:
            row = min(vector)
            a = vector[row]
            if row not in self.pivots:
                self.pivots[row] = ({r:c/a for r,c in vector.items()},
                                    {i:c/a for i,c in lift.items()})
                self.selected.append(index)
                return True, lift
            old, old_lift = self.pivots[row]
            accumulate(vector, old, -a)
            accumulate(lift, old_lift, -a)
        self.relations.append(lift)
        return False, lift

    def solve(self, column):
        vector = {r:(fmpq(c.numerator,c.denominator) if isinstance(c,F) else fmpq(c)) for r,c in column.items() if c}
        lift = {}
        for row, (old, old_lift) in sorted(self.pivots.items()):
            a = vector.get(row, 0)
            if a:
                accumulate(vector, old, -a)
                accumulate(lift, old_lift, a)
        return vector, lift

    def __len__(self):
        return len(self.pivots)


def primitive(row):
    denominator = lcm(*(int(c.denominator) for c in row.values()))
    integers = {i:int(c*denominator) for i,c in row.items()}
    content = gcd(*(abs(c) for c in integers.values()))
    return {i:c//content for i,c in integers.items()}


def rank(columns):
    span = Span()
    for i,column in enumerate(columns):
        span.add(column,i)
    return len(span)


def reduced_rows(rows):
    span = Span()
    for i,row in enumerate(rows):
        span.add(row,i)
    pivots = {m:row.copy() for m,(row,lift) in span.pivots.items()}
    for pivot,row in sorted(pivots.items(),reverse=True):
        for earlier,old in pivots.items():
            if earlier < pivot and pivot in old:
                accumulate(old,row,-old[pivot])
    return [primitive(row) for _,row in sorted(pivots.items())]


def encode_expression(expression, variables):
    polynomial = S.Poly(expression,*variables,domain=S.QQ)
    result = []
    for monomial,coefficient in polynomial.terms():
        indices = [i for i,exponent in enumerate(monomial) for _ in range(exponent)]
        result.append([indices,str(coefficient)])
    restored = sum(S.Rational(c)*S.prod(variables[i] for i in monomial)
                   for monomial,c in result)
    assert S.expand(restored-expression) == 0
    return result


def source_point():
    row = {i:J.evaluate(c) for i,c in J.family_row('seventh').items()}
    base = J.from_B(row)
    centers = [J.from_matrix(matrix) for matrix in CENTERS]
    assert all(not any(P.lie_derivative(z,base)) for z in centers)
    assert not J.matrix_bracket(*CENTERS)
    extra = P.wedge(*centers)
    content = gcd(*(abs(int(c)) for p in extra for c in p.values()))
    assert content == 2
    pair_indices = {pair:i for i,pair in enumerate(P.gpairs)}
    matrix_indices = {ij:i for i,ij in enumerate(P.labels)}
    for ij,c in CENTERS[0].items():
        for kl,d in CENTERS[1].items():
            i,j = matrix_indices[ij],matrix_indices[kl]
            if i == j:
                continue
            k = pair_indices[min(i,j),max(i,j)]
            row[k] = row.get(k,F(0))+F(c*d,content)*(1 if i<j else -1)
    left = [[F(c) for c in r] for r in CONJUGATOR]
    right = [[F(c) for c in r] for r in INVERSE]
    conjugated = conjugate_B(row,left,right)
    q = J.from_B(QROW)
    assert not any(P.badd(q,conjugated,-2401))
    assert not any(P.linearized(q,q))
    assert not P.bivector_pfaffian(q)
    return q


def radical_certificate(equations):
    x = S.symbols('x0:26')
    polynomials = [sum(c*x[a]*x[b] for (a,b),c in row.items()) for row in equations]
    assert {(21,21):1} in equations and {(25,25):1} in equations
    core_indices = [5,14,20,22,23,24]
    core_variables = [x[i] for i in core_indices]
    core = []
    for row in equations:
        row = {m:c for m,c in row.items() if not {21,25}.intersection(m)}
        if row and {i for m in row for i in m} <= set(core_indices):
            core.append(sum(c*x[a]*x[b] for (a,b),c in row.items()))
    assert len(core) == 9
    core_basis = S.groebner(core,*core_variables,order='grevlex',domain=S.QQ)
    lines = S.Matrix([[0,0,1,0,0,0],
                      [119000,-10500,-25,50,6,1],
                      [35000,3500,-25,50,6,1],
                      [S.Rational(-35000,3),S.Rational(-17500,3),
                       S.Rational(-175,3),50,S.Rational(20,3),1]]).T
    assert lines.rank() == 4
    axes = lines[:4,:].inv()*S.Matrix(core_variables[:4])
    annihilators = [sum(c*y for c,y in zip(v,core_variables))
                   for v in lines.T.nullspace()]
    cross_products = [axes[i]*axes[j] for i,j in combinations(range(4),2)]
    core_radical = [S.Poly(p,*core_variables).clear_denoms()[1].primitive()[1].as_expr()
                    for p in annihilators+cross_products]
    powers = [3,3]+[2]*6
    for generator,power in zip(core_radical,powers):
        assert core_basis.reduce(S.expand(generator**power))[1] == 0
    for j in range(4):
        substitution = dict(zip(core_variables,lines[:,j]))
        assert all(S.expand(p.subs(substitution)) == 0 for p in core)

    substitutions=[{5:0,14:0,22:0,23:0,24:0},{23:6*x[24],22:50*x[24],20:-25*x[24],14:-10500*x[24],5:119000*x[24]},
     {23:6*x[24],22:50*x[24],20:-25*x[24],14:3500*x[24],5:35000*x[24]},
     {23:S.Rational(20,3)*x[24],22:50*x[24],20:S.Rational(-175,3)*x[24],14:S.Rational(-17500,3)*x[24],5:S.Rational(-35000,3)*x[24]}]
    extra_primes=[
    [-49725*x[17]**2-61175*x[17]*x[18]-14100*x[18]**2+98375*x[17]*x[19]+67250*x[18]*x[19]-46250*x[19]**2+12*x[9]*x[20]+3644375*x[17]*x[20]+5788125*x[18]*x[20]-4673375*x[19]*x[20]-105884100*x[20]**2,
    2*x[16]+30*x[17]+95*x[18]-50*x[19]-1715*x[20],x[15]+105*x[19],x[13],x[12]-155*x[17]-345*x[18]+375*x[19]+18865*x[20],x[10]],
    [101*x[17]-x[18]-145*x[19]-603680*x[24],505*x[15]+606*x[16]+18375*x[18]+83825*x[19]+180075000*x[24],101*x[12]-3232*x[16]-119000*x[18]-4200*x[19]-57624000*x[24],x[10],x[6]-6*x[13],101*x[3]+9696*x[16]+87500*x[18]+173600*x[19]+2381792000*x[24],5*x[0]+7*x[4]-30*x[9]],
    [56*x[16]*x[19]+980*x[19]**2+7*x[0]*x[24]+7*x[4]*x[24]-18*x[9]*x[24]+13445600*x[19]*x[24],25*x[18]-11*x[19]-150920*x[24],25*x[17]-36*x[19]-150920*x[24],5*x[15]+6*x[16]+910*x[19]+2881200*x[24],x[12],x[10],x[3]-96*x[16]-1260*x[19]-17287200*x[24]],
    [-5971875*x[18]**2+3491250*x[18]*x[19]-441000*x[19]**2+1344*x[0]*x[24]-10368*x[9]*x[24]+2857190000*x[18]*x[24]-1613472000*x[19]*x[24]+1844736320000*x[24]**2,
    18*x[17]+57*x[18]-30*x[19]-54880*x[24],72*x[16]-2625*x[18]+1050*x[19]+4802000*x[24],4*x[15]+875*x[18]+350*x[19]-960400*x[24],9*x[12]-13125*x[18]+2100*x[19]+9604000*x[24],x[10],x[6]+10*x[13],x[3]-17500*x[18]+4200*x[19]+19208000*x[24]]]
    linear1 = 13*x[17]+12*x[18]-10*x[19]
    linear2 = x[12]+10*x[15]-20*x[16]+1075*x[17]-825*x[18]+75*x[19]
    zero_indices = [5,14,20,21,22,23,24,25]
    zero_substitution = {x[i]:0 for i in zero_indices}
    zero_polynomials = [S.expand(p.subs(zero_substitution)) for p in polynomials]
    zero_expected = [x[10]*x[13],x[10]*x[6],linear1*linear2]
    def coefficient_row(p):
        return {m:F(c) for m,c in S.Poly(p,*x).terms()}
    actual_rows = [coefficient_row(p) for p in zero_polynomials if p]
    expected_rows = [coefficient_row(p) for p in zero_expected]
    assert rank(actual_rows) == rank(expected_rows) == rank(actual_rows+expected_rows) == 3
    primes = [[x[i] for i in zero_indices]+additional+[linear]
              for additional in [[x[10]],[x[13],x[6]]]
              for linear in [linear1,linear2]]
    localization_records = []
    expected_powers = [[2,1,2,1,2,1],[2,2,2,1,1,2,3],
                       [2,2,2,2,2,1,2],[2,2,2,2,2,1,1,2]]
    for j,substitution in enumerate(substitutions):
        substitution.update({21:0,25:0})
        sub = {x[i]:v for i,v in substitution.items()}
        restricted = [S.expand(p.subs(sub,simultaneous=True)) for p in polynomials]
        restricted = [p for p in restricted if p]
        active = sorted(set().union(*(p.free_symbols for p in restricted)),key=x.index)
        gb = S.groebner(restricted,*active,order='grevlex',domain=S.QQ)
        prime = S.groebner(extra_primes[j],*active,order='grevlex',domain=S.QQ)
        assert all(prime.reduce(p)[1] == 0 for p in restricted)
        parameter = x[20] if j == 0 else x[24]
        for generator,power in zip(extra_primes[j],expected_powers[j]):
            assert gb.reduce(S.expand(generator*parameter**power))[1] == 0
        assert prime.reduce(parameter)[1] != 0
        primes.append([x[i]-v for i,v in substitution.items()]+extra_primes[j])
        localization_records.append({'core_line':j,'parameter_index':20 if j==0 else 24,
                                     'denominator_powers':expected_powers[j]})
    dimensions,quadratic_ranks,prime_bases = [],[],[]
    for prime in primes:
        linear = [p for p in prime if S.Poly(p,*x).total_degree() == 1]
        quadratic = [p for p in prime if S.Poly(p,*x).total_degree() == 2]
        linear_basis = S.groebner(linear,*x,order='lex',domain=S.QQ)
        assert len(quadratic) <= 1
        qr = 0
        if quadratic:
            q = linear_basis.reduce(quadratic[0])[1]
            qr = S.hessian(q,x).rank()
            assert qr == 4
        dimensions.append(26-len(linear_basis.polys)-len(quadratic))
        quadratic_ranks.append(qr)
        gb = S.groebner(prime,*x,order='grevlex',domain=S.QQ)
        assert all(gb.reduce(p)[1] == 0 for p in polynomials)
        prime_bases.append(gb)
    assert dimensions == [16,16,15,15,13,12,12,11]
    for i,prime in enumerate(primes):
        for j,gb in enumerate(prime_bases):
            if i != j:
                assert any(gb.reduce(p)[1] != 0 for p in prime)
    return {
        'minimal_prime_count':8,'dimensions':dimensions,
        'quadratic_ranks_after_linear_equations':quadratic_ranks,
        'core_variable_indices':core_indices,
        'four_independent_core_lines':[[str(c) for c in lines[:,j]] for j in range(4)],
        'core_radical_generator_powers':powers,
        'localization_certificates':localization_records,
        'minimal_prime_generators':[[encode_expression(p,x) for p in prime] for prime in primes],
        'full_higher_order_local_decomposition_claimed':False,
    }


def compute():
    q = source_point()
    assert rank([P.sparse_column(b) for b in P.B]) == 252
    image = Span()
    for i,b in enumerate(P.B):
        image.add(P.sparse_column(P.linearized(q,b)),i)
    assert len(image) == 208
    orbit = [P.lie_derivative(v,q) for v in P.vectors]+[q]
    tangent = Span()
    for i,v in enumerate(orbit):
        tangent.add(P.sparse_column(v),i)
    assert len(tangent) == 18
    assert rank([P.sparse_column(v) for v in orbit[:-1]]) == 17
    normals,normal_rows = [],[]
    order = sorted(image.relations,key=lambda r:(len(r),sum(abs(int(c.numerator)).bit_length()
                                                           for c in r.values())))
    for relation in order:
        row = primitive(relation)
        v = J.from_B(row)
        if tangent.add(P.sparse_column(v),25+len(normals))[0]:
            normals.append(v)
            normal_rows.append(row)
    assert len(tangent) == 44 and len(normals) == 26
    assert rank([P.sparse_column(v) for v in orbit+normals]
                +[P.sparse_column(P.B[i]) for i in image.selected]) == 252

    lie_vectors = [J.from_matrix(row) for row in LIE]
    assert all(not any(P.lie_derivative(v,q)) for v in lie_vectors)
    assert rank(LIE) == 7
    assert all(i<j for row in LIE for i,j in row)
    matrices = []
    for row in LIE:
        m = S.zeros(5)
        for (i,j),c in row.items():
            m[i,j] = c
        matrices.append(m)
    flag = S.zeros(5,0)
    flag_dimensions = []
    while flag.cols < 5:
        quotient = S.Matrix.hstack(*flag.T.nullspace()).T if flag.cols else S.eye(5)
        equations = S.Matrix.vstack(*(quotient*m for m in matrices))
        flag = S.Matrix.hstack(*equations.nullspace())
        flag_dimensions.append(flag.cols)
    assert flag_dimensions == [2,3,4,5]

    _,solver = coordinates_in_span([P.sparse_column(v) for v in orbit+normals])
    columns = [{} for _ in normals]
    for j,v in enumerate(lie_vectors):
        for i,n in enumerate(normals):
            residual,coordinates = solver(P.sparse_column(P.lie_derivative(v,n)))
            assert not residual
            columns[i].update({(j,k-25):c for k,c in coordinates.items() if k>=25})
    socle_rank,socle = rational_kernel(columns)
    assert socle_rank == 22
    expected_columns = [{i:F(c) for i,c in row.items()} for row in SOCLE]
    assert rank(socle+expected_columns) == rank(expected_columns) == 4
    invariant_vectors = []
    for row in SOCLE:
        v = [{} for _ in P.pairs]
        for i,c in row.items():
            v = P.badd(v,normals[i],c)
        invariant_vectors.append(v)
    for a,b in combinations_with_replacement([q]+invariant_vectors,2):
        assert not any(P.linearized(a,b))

    equations = {}
    for i,j in combinations_with_replacement(range(26),2):
        rhs = P.sparse_column(P.linearized(normals[i],normals[j]))
        if i == j:
            rhs = {r:fmpq(c,2) for r,c in rhs.items()}
        residual,_ = image.solve(rhs)
        for r,c in residual.items():
            equations.setdefault(r,{})[i,j] = c
    assert len(equations) == 1910
    quadratic_basis = reduced_rows(equations.values())
    assert len(quadratic_basis) == 36
    radical = radical_certificate(quadratic_basis)

    seven = [normals[i] for i in LINEAR_SEVEN]
    for a,b in combinations_with_replacement([q]+seven,2):
        assert not any(P.linearized(a,b))
    assert rank([P.sparse_column(v) for v in orbit+seven]) == 25
    sample = q
    parameters = [1,2,3,5,7,11,13]
    for c,n in zip(parameters,seven):
        sample = P.badd(sample,n,c)
    assert not any(P.linearized(sample,sample))
    rank_six = numeric_rank_witness(sample)
    assert rank_six['rank_lower_bound'] == 6
    sample_orbit = [P.lie_derivative(v,sample) for v in P.vectors]
    sample_ranks = [rank([P.sparse_column(v) for v in sample_orbit]),
                    rank([P.sparse_column(v) for v in sample_orbit+[sample]]),
                    rank([P.sparse_column(v) for v in sample_orbit+[sample]+seven]),
                    252-rank([P.sparse_column(P.linearized(sample,b)) for b in P.B])]
    assert sample_ranks == [19,20,25,40]
    return {
        'date':'2026-12-06','version':'v0.10',
        'base':'E_seventh open orbit; 2401 times a rational G conjugate',
        'base_B_coefficients':QROW,'conjugator':CONJUGATOR,'inverse':INVERSE,
        'full_tangent_dimension':44,'G_orbit_dimension':17,'H_orbit_dimension':18,
        'full_normal_dimension':26,'Jacobi_image_dimension':208,
        'normal_B_coefficients':normal_rows,
        'identity_stabilizer_Lie_matrices':[[[list(ij),c] for ij,c in row.items()] for row in LIE],
        'identity_stabilizer_is_unipotent':True,'common_annihilation_flag_dimensions':flag_dimensions,
        'disconnected_stabilizer_components_classified':False,
        'normal_invariant_dimension':4,'normal_invariant_basis':SOCLE,
        'invariant_affine_four_is_exactly_Poisson':True,
        'full_quadratic_obstruction_rank':36,'raw_projected_Jacobi_row_count':1910,
        'quadratic_obstruction_generators':[[[list(m),c] for m,c in sorted(row.items())]
                                           for row in quadratic_basis],
        'quadratic_radical':radical,
        'full_local_dimension_upper_bound':34,
        'linear_seven_normal_indices':LINEAR_SEVEN,
        'linear_seven_H_saturation_dimension_lower_bound':25,
        'linear_seven_rank_six_parameters':parameters,'linear_seven_rank_six_witness':rank_six,
        'linear_seven_sample_G_H_family_tangent_dimensions':sample_ranks,
        'all_local_components_classified':False,'containing_known_components_identified':False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute()))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: seventh local 26-normal quadratic ideal, eight radical primes, '
          'unipotent stabilizer, invariant A4 and exact Poisson A7; higher branches open')
