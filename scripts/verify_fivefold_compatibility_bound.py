#!/usr/bin/env python3
"""The full rank-three compatibility locus has dimension at most eleven.

Reconstruct the full weight-three model over Q, and restrict to a fixed
eleven-dimensional linear subspace.  A nonzero 198-by-198 minor defines
330 rational linear syzygies of the restricted 48-by-3 matrix.  Their
products with the cubic constant vector are quartic necessary conditions.
A nonzero 3003-by-3003 degree-five Macaulay minor proves that these and
the original three quadrics and pure cubic have no projective zero.

Both minors are checked modulo 32003, which is prime to every denominator.
The rational syzygies are defined by the inverse of the selected minor;
no characteristic-zero rank upper bound is inferred from modular vanishing.
The manuscript proves the projective-dimension and full tangent-cone steps.
No component decomposition of the full higher-weight scheme is asserted.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement as cwr
from pathlib import Path
import gc
import json
import time
from flint import fmpq as F, fmpq_mat, nmod_mat, nmod_mpoly_ctx
import verify_fivefold_cubic_obstructions as C

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_compatibility_bound.json'
PRIME = 32003
VARIABLES = 11
DEGREE = 5
MODULE_PIVOT_COLUMNS = list(range(195))+[198,199,231]
LINEAR_SECTION = [
    [-1,0,-1,1,-1,1,-1,0,0,-1,-1],
    [-1,-1,-1,-1,-1,1,1,0,1,0,1],
    [1,1,0,1,0,1,-1,-1,1,1,1],
    [0,1,0,0,-1,-1,-1,-1,1,1,1],
    [0,1,0,0,-1,0,-1,-1,0,-1,1],
    [-1,0,-1,1,-1,0,-1,1,0,0,0],
    [1,0,-1,-1,0,0,0,0,1,1,0],
    [-1,0,0,0,0,-1,-1,-1,-1,0,0],
    [-1,-1,-1,1,-1,1,1,1,1,1,-1],
    [0,-1,-1,0,1,0,1,-1,0,-1,1],
    [-1,0,0,1,-1,0,-1,1,1,1,-1],
    [-1,1,0,-1,0,0,0,0,1,-1,1],
    [-1,0,1,0,1,-1,-1,-1,-1,1,-1],
    [1,1,1,1,0,0,1,0,-1,1,0],
    [-1,-1,-1,0,0,0,-1,-1,0,0,-1],
    [0,0,0,0,0,0,1,-1,1,0,-1],
    [0,-1,-1,-1,0,1,1,1,-1,0,1],
    [1,1,-1,0,0,1,0,-1,1,0,1],
    [-1,-1,0,1,1,0,-1,0,0,1,-1],
    [1,1,1,-1,1,0,1,-1,-1,-1,0],
    [1,-1,-1,1,0,1,0,1,0,-1,0],
    [1,1,0,0,1,0,-1,1,-1,-1,0],
]


def reduction(value):
    value = F(value)
    numerator,denominator = int(value.p),int(value.q)
    assert denominator % PRIME
    return numerator % PRIME*pow(denominator,-1,PRIME) % PRIME


def reconstruct():
    old,stage = C.compute()
    assert old == json.loads(C.CERTIFICATE.read_text())
    assert fmpq_mat(LINEAR_SECTION).rank() == VARIABLES
    rows = [stage['raw_rows'][i] for i in old['selected_48_rows']]
    source = nmod_mpoly_ctx.get(tuple('x'+str(j) for j in range(22)),modulus=PRIME)
    target = nmod_mpoly_ctx.get(tuple('u'+str(j) for j in range(VARIABLES)),modulus=PRIME)
    u = target.gens()
    zero = u[0]-u[0]
    forms = [sum((a*u[j] for j,a in enumerate(row)),zero) for row in LINEAR_SECTION]

    def restrict(polynomial):
        data = {}
        for monomial,a in polynomial.items():
            exponent = [0]*22
            for j in monomial:
                exponent[j] += 1
            data[tuple(exponent)] = reduction(a)
        return source.from_dict(data).compose(*forms)

    first = [restrict(q) for q in stage['quadrics']+[stage['pure_cubic']]]
    constants = [restrict({m:a for m,a in row.items() if len(m) == 3}) for row in rows]
    # These coefficients are formed over Q before the controlled reduction.
    coeffs = [[[sum((F(a)*LINEAR_SECTION[m[0]][ell]
                    for m,a in row.items() if len(m) == 2 and m[1] == 22+k),F(0))
                for ell in range(VARIABLES)] for k in range(3)] for row in rows]
    degree_two = list(cwr(range(VARIABLES),2))
    monomial_index = {m:j for j,m in enumerate(degree_two)}
    height = 3*len(degree_two)
    width = 48*VARIABLES
    assert (height,width) == (198,528)
    matrix = nmod_mat(height,width,PRIME)
    for i in range(48):
        for j in range(VARIABLES):
            for k in range(3):
                for ell,a in enumerate(coeffs[i][k]):
                    if a:
                        r = k*len(degree_two)+monomial_index[tuple(sorted((j,ell)))]
                        matrix[r,i*VARIABLES+j] = reduction(a)
    pivot = nmod_mat([[matrix[i,j] for j in MODULE_PIVOT_COLUMNS]
                     for i in range(height)],PRIME)
    determinant = int(pivot.det())
    assert determinant == 6599
    solved = pivot.inv()*matrix
    assert all(int(solved[i,j]) == int(i == k)
               for k,j in enumerate(MODULE_PIVOT_COLUMNS) for i in range(height))
    free = [j for j in range(width) if j not in MODULE_PIVOT_COLUMNS]
    assert len(free) == 330
    quartics = []
    for j in free:
        row,multiplier = divmod(j,VARIABLES)
        polynomial = u[multiplier]*constants[row]
        for i,column in enumerate(MODULE_PIVOT_COLUMNS):
            a = int(solved[i,j])
            if a:
                row,multiplier = divmod(column,VARIABLES)
                polynomial -= a*u[multiplier]*constants[row]
        assert polynomial and all(sum(m) == 4 for m in polynomial.to_dict())
        quartics.append(polynomial)
    # The Q-syzygy for a free j is e_j - A_P^(-1)A_j in pivot positions.
    # Since det(A_P) is a unit in Z_(PRIME), solved and these quartics are
    # precisely the reductions of those rationally defined polynomials.
    information = {
        'source_raw_weight_three_sha256':old['raw_weight_three_sha256'],
        'source_quadrics_sha256':old['quadrics_sha256'],
        'source_pure_cubic_sha256':old['pure_cubic_sha256'],
        'linear_section_matrix_x_equals_Au':LINEAR_SECTION,
        'linear_section_rank_over_Q':VARIABLES,
        'linear_syzygy_coefficient_matrix_shape':[height,width],
        'linear_syzygy_pivot_columns':MODULE_PIVOT_COLUMNS,
        'linear_syzygy_pivot_determinant_mod_prime':determinant,
        'rational_syzygy_definition':'r_j=e_j-sum_i((A_P^-1*A_j)_i*e_{P_i}) for every nonpivot column j',
        'rational_syzygy_count':len(free),
        'all_denominators_prime_to_certificate_prime':True,
        'all_nonzero_points_of_section_have_M_rank_three_uses_surjectivity_proof':True,
    }
    return first+quartics,information


def macaulay_rows(polynomials):
    monomials = list(cwr(range(VARIABLES),DEGREE))
    index = {m:j for j,m in enumerate(monomials)}
    rows,terms = [],[]
    for generator,polynomial in enumerate(polynomials):
        entry = [(tuple(j for j,e in enumerate(exponent) for _ in range(e)),int(a))
                 for exponent,a in sorted(polynomial.to_dict().items())]
        degree = len(entry[0][0])
        assert all(len(m) == degree for m,a in entry)
        terms.append(entry)
        for multiplier in cwr(range(VARIABLES),DEGREE-degree):
            rows.append((generator,multiplier))
    assert (len(polynomials),len(rows),len(monomials)) == (334,4554,3003)
    return index,rows,terms


def certify(polynomials,saved=None):
    index,rows,terms = macaulay_rows(polynomials)
    size = len(index)
    if saved is None:
        matrix = nmod_mat(size,len(rows),PRIME)
        for i,(generator,multiplier) in enumerate(rows):
            for monomial,a in terms[generator]:
                matrix[index[tuple(sorted(monomial+multiplier))],i] = a
        _,rank = matrix.rref(inplace=True)
        assert rank == size
        selected,cursor = [],0
        for i in range(size):
            while not matrix[i,cursor]:
                cursor += 1
            assert matrix[i,cursor] == 1
            selected.append(cursor)
            cursor += 1
        del matrix
        gc.collect()
    else:
        selected = saved['selected_rows']
    assert len(selected) == size and sorted(set(selected)) == selected
    square = nmod_mat(size,size,PRIME)
    for i,source in enumerate(selected):
        generator,multiplier = rows[source]
        for monomial,a in terms[generator]:
            square[i,index[tuple(sorted(monomial+multiplier))]] = a
    determinant = int(square.det())
    assert determinant == 28518
    result = {
        'generator_degrees':[2,2,2,3]+[4]*330,
        'generators_mod_prime_sha256':sha256('\n'.join(map(str,polynomials)).encode()).hexdigest(),
        'Macaulay_degree':DEGREE,'Macaulay_rows':len(rows),'Macaulay_columns':size,
        'selected_rows':selected,'selected_square_determinant_mod_prime':determinant,
        'rank_over_Q':size,
    }
    if saved is not None:
        assert result == saved
    return result


def compute(write=False):
    started = time.monotonic()
    saved = None if write else json.loads(CERTIFICATE.read_text())
    polynomials,information = reconstruct()
    result = {
        'version':'v0.33','date':'2026-12-08','field':'Q',
        'modular_certificate_prime':PRIME,
        'necessary_locus':'V(q0,q1,q2,p,I4([M|c])) in A22, using all augmented minors',
        'compatibility_locus_affine_dimension_upper_bound':11,
        'full_local_dimension_upper_bound':24,
        'restored_zero_weight_dimension':3,'restored_orbit_dimension':10,
        'geometry_uses_manuscript_projective_and_initial_form_proofs':True,
        'rank_three_components_not_decomposed':True,
        'full_higher_weight_components_not_exhausted':True,
        **information,
        'degree_five_certificate':certify(polynomials,None if saved is None else saved['degree_five_certificate']),
    }
    if write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == saved
    print('PASS: full rank-three compatibility dimension <=11; full local dimension <=24 (%.2fs)' %
          (time.monotonic()-started),flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    compute(parser.parse_args().write)
