#!/usr/bin/env python3
"""All-direction fourth-order initial equations at a rank-six seventh point.

This point has full tangent 30 and H orbit 22. All eight normal directions
and all image corrections through degree four are regenerated. Constant
row combinations, ordered by degree, produce genuine initial equations of
the full formal Kuranishi ideal (not equations of a closed restriction).
Their radical is (x5,x6,x7), proved by exact powers x5^6,x6^3,x7^3.
This computation alone bounds the local dimension between 25 and 27.
The separate verify_ga3_seventh_degeneration establishes membership in
C_(26,Ga^3), raising the lower bound to 26.  A 27-dimensional component,
uniqueness and complete integration are NOT asserted.

Requires SymPy and python-flint; typically several minutes. No scratch or
Singular input is read. Large Taylor coefficient arrays are not stored.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json
import time

from flint import fmpq
import sympy as S
import polyvectors as P
import verify_mixed_pj_seventh_local as L

CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates' / 'mixed_pj_seventh_probe.json'
ADDITIONS = {68:1,72:2,73:75,45:-42,77:125,24:70,185:175,52:-98}
STABILIZER = [{(0,4):1},{(1,4):1},{(0,3):14,(2,4):25}]


def encode_parameter_polynomial(polynomial):
    return [[list(m),str(c)] for m,c in sorted(polynomial.items(),key=lambda z:(len(z[0]),z[0]))]


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def initial_rows(rows):
    pivots = {}
    for row in rows.values():
        vector = row.copy()
        while vector:
            monomial = min(vector,key=lambda m:(len(m),m))
            coefficient = vector[monomial]
            if monomial not in pivots:
                pivots[monomial] = {m:c/coefficient for m,c in vector.items()}
                break
            L.accumulate(vector,pivots[monomial],-coefficient)
    initial = []
    for monomial,row in pivots.items():
        initial.append(L.primitive({m:c for m,c in row.items() if len(m)==len(monomial)}))
    return initial


def compute():
    started = time.monotonic()
    q = P.badd(L.source_point(),L.J.from_B(ADDITIONS))
    assert not any(P.linearized(q,q))
    image = L.Span()
    for i,b in enumerate(P.B):
        image.add(P.sparse_column(P.linearized(q,b)),i)
    assert len(image) == 222
    orbit = [P.lie_derivative(v,q) for v in P.vectors]+[q]
    tangent = L.Span()
    for i,v in enumerate(orbit):
        tangent.add(P.sparse_column(v),i)
    assert len(tangent) == 22
    assert L.rank([P.sparse_column(v) for v in orbit[:-1]]) == 21
    normals,normal_rows = [],[]
    order = sorted(image.relations,key=lambda r:(len(r),sum(abs(int(c.numerator)).bit_length()
                                                           for c in r.values())))
    for relation in order:
        row = L.primitive(relation)
        n = L.J.from_B(row)
        if tangent.add(P.sparse_column(n),25+len(normals))[0]:
            normals.append(n)
            normal_rows.append(row)
    assert len(tangent) == 30 and len(normals) == 8
    assert L.rank([P.sparse_column(v) for v in orbit+normals]
                  +[P.sparse_column(P.B[i]) for i in image.selected]) == 252
    assert normal_rows[:3] == [{68:1},{123:1},{77:25,24:14}]
    stab_vectors = [L.J.from_matrix(row) for row in STABILIZER]
    assert all(not any(P.lie_derivative(v,q)) for v in stab_vectors)
    assert L.rank(STABILIZER) == 3
    for a,b in combinations_with_replacement(STABILIZER,2):
        assert not L.J.matrix_product(a,b)
        assert not L.J.matrix_product(b,a)
    for a,b in combinations_with_replacement([q]+normals[:3],2):
        assert not any(P.linearized(a,b))
    assert L.rank([P.sparse_column(v) for v in orbit+normals[:3]]) == 25
    wedges = [P.wedge(stab_vectors[i],stab_vectors[j]) for i in range(3) for j in range(i+1,3)]
    assert L.rank([P.sparse_column(v) for v in orbit+normals[:3]+wedges]) == 25
    rank_six = L.numeric_rank_witness(q)
    assert rank_six['rank_lower_bound'] == 6

    # Solve all 222 image equations recursively. Obstruction coordinates
    # remain unrestricted; no normal variable is set to zero.
    terms = {(i,):n for i,n in enumerate(normals)}
    rows = {}
    stage_records = []
    for degree in [2,3,4]:
        old = sorted(terms.items(),key=lambda item:(len(item[0]),item[0]))
        rhs = {}
        for i,(monomial,a) in enumerate(old):
            for other,b in old[i:]:
                if len(monomial)+len(other) != degree:
                    continue
                column = P.sparse_column(P.linearized(a,b))
                key = tuple(sorted(monomial+other))
                L.accumulate(rhs.setdefault(key,{}),column,
                             fmpq(1,2) if monomial==other else fmpq(1))
        corrections = 0
        for monomial,column in rhs.items():
            residual,lift = image.solve(column)
            for row,coefficient in residual.items():
                rows.setdefault(row,{})[monomial] = coefficient
            if lift:
                terms[monomial] = L.J.from_B({i:-c for i,c in lift.items()})
                corrections += 1
        initials = initial_rows(rows)
        counts = Counter(len(next(iter(p))) for p in initials)
        stage_records.append({'degree':degree,'image_correction_monomials':corrections,
                              'initial_equation_counts':dict(sorted(counts.items()))})
        print('seventh probe: degree',degree,'initial counts',dict(counts),
              'seconds',round(time.monotonic()-started,1),flush=True)
    assert len(rows) == 2241
    assert Counter(len(next(iter(p))) for p in initials) == {2:2,3:18,4:77}
    x = S.symbols('x0:8')
    polynomials = [sum(c*S.prod(x[i] for i in m) for m,c in p.items()) for p in initials]
    # Every generator vanishes on the indicated five-dimensional linear
    # subspace, and the reverse radical containment has small power witnesses.
    assert all(all(any(i>=5 for i in monomial) for monomial in p) for p in initials)
    groebner = S.groebner(polynomials,*x,order='grevlex',domain=S.QQ)
    assert len(groebner.polys) == 18
    for i,power in [(5,6),(6,3),(7,3)]:
        assert groebner.reduce(x[i]**power)[1] == 0
    encoded_initial = [encode_parameter_polynomial(p) for p in initials]
    encoded_gb = [L.encode_expression(p.as_expr(),x) for p in groebner.polys]
    return {
        'date':'2026-12-06','version':'v0.10',
        'base_additional_B_coefficients':ADDITIONS,
        'full_tangent_dimension':30,'G_orbit_dimension':21,'H_orbit_dimension':22,
        'normal_dimension':8,'Jacobi_image_dimension':222,
        'normal_B_coefficients':normal_rows,
        'stabilizer_Lie_matrices':[[[list(ij),c] for ij,c in row.items()] for row in STABILIZER],
        'identity_stabilizer_is_Ga_cubed':True,
        'exact_affine_three_normal_indices':[0,1,2],
        'orbit_affine_three_and_stabilizer_wedges_rank':25,
        'rank_six_witness':rank_six,'stages':stage_records,
        'all_normal_directions_retained':True,'all_chart_Jacobi_coefficients_retained':True,
        'raw_projected_row_count_through_four':2241,
        'initial_equation_counts':{'2':2,'3':18,'4':77},
        'initial_equations_canonical_sha256':digest(encoded_initial),
        'groebner_basis_size':18,'groebner_canonical_sha256':digest(encoded_gb),
        'radical_coordinate_indices':[5,6,7],
        'power_memberships':{'x5':6,'x6':3,'x7':3},
        'normal_tangent_cone_support_is_contained_in_A5':True,
        'full_local_dimension_bounds':[25,27],
        'a_27_dimensional_component_certified':False,
        'all_local_components_classified':False,
        'known_containing_component_identified':False,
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
    print('PASS: all eight seventh-probe normals through degree four; '
          'radical (x5,x6,x7); full local dimension between 25 and 27')
