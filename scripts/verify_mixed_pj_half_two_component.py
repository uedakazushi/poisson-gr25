#!/usr/bin/env python3
"""A 26-dimensional component with generic Ga^3 stabilizer of type (2,3).

The four-parameter Poisson family is polynomial of degree three.  Its
whole image is fixed by <E15,E25,E24>.  Full Jacobi, all five normal
quadratic obstructions, orbit dimensions, and the transverse rank are
regenerated over Q.  The full quadratic obstruction is a nonzero square,
so the local dimension is at most 26; the actual family gives the lower
bound.  The companion verify_mixed_pj_half_two_thickness.py supplies the
additional identity proving the full formal double structure.

The fixed Poisson scheme is smooth of dimension 16 at the base point.
The full Poisson tangent space has dimension 27 both there and at the
specified additional sample.  Generic length two uses the companion's
polynomial thickening, rather than these two tangent dimensions alone.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
import json

import sympy as S
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_mixed_pj_half as Half
from verify_mixed_pj_half_boundary import ADDITIONAL_WITNESSES, DIRECTIONS
from verify_mixed_branch_a import conjugate_B, from_B
from verify_borel_reduction import BWEIGHTS

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'mixed_pj_half_two_component.json'
BASE_B = {
    6:-16,24:2,27:-93,28:3,32:-16,45:-62,47:-12,48:372,
    49:-93,57:-16,66:-20,67:-1,68:-94,69:16,83:4,84:4,85:4,
    88:15,109:-120,110:10,131:10,136:210,137:210,138:-720,
    139:90,152:-20,154:10,155:10,
}
TERMS_B = {
    (0,):{45:2,48:-12,49:3},
    (1,):{68:1},
    (2,):{27:4,47:1,48:-31,109:10,136:-10,137:-10,138:30},
    (3,):{6:32,24:-4,32:32,45:124,57:32,83:-8,84:-8,85:-8,147:5},
    (0,2):{48:1},
    (0,3):{45:-4},
    (2,3):{6:F(-8,3),24:F(1,3),32:F(-8,3),45:F(-31,3),
           57:F(-8,3),83:F(2,3),84:F(2,3),85:F(2,3)},
    (0,2,3):{45:F(1,3)},
}
STABILIZER_ROOTS = [(0,4),(1,4),(1,3)]
NORMALIZER_ROOTS = [(0,2),(0,3),(0,4),(1,0),(1,2),(1,3),
                    (1,4),(2,3),(2,4),(3,4)]
NORMALIZER_SPAN_B = [
    {6:4,32:4,57:4,83:-1,84:-1,85:-1},
    {24:1},{27:1},{28:1},{45:1},{47:1},{48:1},{49:1},
    {66:1,154:1},{67:1},{68:1},{69:1},{88:1},{105:1},{106:1},
    {109:1,138:-1,139:1},{110:1,131:1,154:-1,155:1},
    {123:1},{126:1},{127:1},{136:1,137:1,138:-4,139:1},
    {142:1},{143:1},{147:1},{152:1,154:-2},
]
CONJUGATOR = [
    [0,1,0,0,0],
    [0,0,1,0,F(-10,81)],
    [F(-7,930),0,0,0,1],
    [1,0,0,0,0],
    [6,0,0,1,0],
]


def encode_B(row):
    return [[i,str(c)] for i,c in sorted(row.items())]


def family_data():
    return {():from_B(BASE_B),**{m:from_B(row) for m,row in TERMS_B.items()}}


def evaluate(terms, values, derivative=None):
    out = [{} for _ in P.pairs]
    for monomial,vector in terms.items():
        indices = list(monomial)
        coefficient = 1
        if derivative is not None:
            coefficient = indices.count(derivative)
            if not coefficient:
                continue
            indices.remove(derivative)
        coefficient *= prod(values[i] for i in indices)
        out = P.badd(out,vector,coefficient)
    return out


def orbit_columns(q):
    return [P.sparse_column(P.lie_derivative(v,q)) for v in P.vectors]


def separation_certificate():
    """Closed flag-incidence obstruction separating the two components.

    The incidence proof is stated in the first-boundary component section.
    The dependency is deliberately one-way: its verifier supplies only
    the explicit base point, while this verifier supplies the invariant
    linear space and the nonmembership check.
    """
    from verify_mixed_pj_half_one_component import BASE_B as FIRST_BASE_B
    canonical = L.Span()
    for i,b in enumerate(P.B):
        canonical.add(P.sparse_column(b),i)
    space = L.Span()
    vectors = []
    for i,row in enumerate(NORMALIZER_SPAN_B):
        vector = from_B(row)
        remainder,coordinates = canonical.solve(P.sparse_column(vector))
        assert not remainder and coordinates == row
        assert space.add(row,i)[0]
        vectors.append(vector)
    assert len(space) == 25
    generators = [P.vf(*ij) for ij in NORMALIZER_ROOTS]+P.vectors[-4:]
    for vector in vectors:
        assert all(not any(P.lie_derivative(P.vf(*ij),vector))
                   for ij in STABILIZER_ROOTS)
        for generator in generators:
            remainder,coordinates = canonical.solve(P.sparse_column(
                P.lie_derivative(generator,vector)))
            assert not remainder and not space.solve(coordinates)[0]
    assert all(not space.solve(row)[0] for row in [BASE_B]+list(TERMS_B.values()))
    first = from_B(FIRST_BASE_B)
    assert L.rank(orbit_columns(first)) == 21
    assert all(not any(P.lie_derivative(P.vf(*ij),first))
               for ij in STABILIZER_ROOTS)
    remainder,coordinates = canonical.solve(P.sparse_column(first))
    assert not remainder
    remainder,_ = space.solve(coordinates)
    assert remainder == {138:1470,139:-1470}
    functional = {138:1,109:1,136:4}
    assert all(sum(row.get(i,0)*c for i,c in functional.items()) == 0
               for row in NORMALIZER_SPAN_B)
    assert sum(coordinates.get(i,0)*c for i,c in functional.items()) == 1470
    return {
        'normalizer_invariant_linear_space_dimension':25,
        'normalizer_invariant_basis_B':[encode_B(row) for row in NORMALIZER_SPAN_B],
        'all_normalizer_Lie_actions_preserve_space':True,
        'all_space_vectors_fixed_by_stabilizer':True,
        'all_second_family_coefficients_belong':True,
        'first_base_G_orbit_dimension':21,
        'first_base_has_exact_same_three_dimensional_stabilizer':True,
        'first_base_remainder_B':encode_B(remainder),
        'annihilating_linear_functional':encode_B(functional),
        'linear_functional_on_first_base':'1470',
        'first_and_second_components_are_distinct_by_proper_flag_incidence':True,
    }


def compute():
    terms = family_data()
    q = terms[()]
    normals = [terms[(i,)] for i in range(4)]

    # Connect the base point to the positive line already defined at r_2.
    source = {int(i):F(c) for i,c in ADDITIONAL_WITNESSES['two']['sample_B'].items()}
    for i,c in DIRECTIONS['two'].items():
        source[i] = source.get(i,0)+F(c,930)
    inverse = S.Matrix(CONJUGATOR).inv()
    inverse = [[F(int(c.p),int(c.q)) for c in row]
               for row in inverse.tolist()]
    assert not any(P.badd(conjugate_B(source,CONJUGATOR,inverse),q,-1))

    # The positive-line orbit closes onto r_2.  The original positive
    # half-slice cocharacter then contracts r_2 to sigma, without a scalar
    # ambiguity.  This puts the whole eighteen-dimensional half orbit in
    # the new component as well as in the two previously known components.
    weight_rows = {}
    for i,c in ADDITIONAL_WITNESSES['two']['sample_B'].items():
        weight = sum(a*b for a,b in zip(BWEIGHTS[i],Half.WEIGHT))
        weight_rows.setdefault(weight,{})[i] = c
    weight_terms = {w:from_B(row) for w,row in weight_rows.items()}
    weight_terms = {w:v for w,v in weight_terms.items() if any(v)}
    assert all(w >= 0 for w in weight_terms)
    assert not any(P.badd(weight_terms[0],from_B(Half.Q),-1))

    jacobi = {}
    for a,b in combinations_with_replacement(sorted(terms),2):
        column = P.sparse_column(P.linearized(terms[a],terms[b]))
        monomial = tuple(sorted(a+b))
        L.accumulate(jacobi.setdefault(monomial,{}),column,F(1,2) if a==b else 1)
    assert len(jacobi) == 36 and all(not row for row in jacobi.values())
    stabilizer = [P.vf(*ij) for ij in STABILIZER_ROOTS]
    assert all(not any(P.lie_derivative(a,v))
               for a in stabilizer for v in terms.values())

    orbit_G = orbit_columns(q)
    orbit_H = orbit_G+[P.sparse_column(q)]
    assert L.rank(orbit_G) == 21 and L.rank(orbit_H) == 22
    full_tangent = L.Span()
    for i,column in enumerate(orbit_H):
        full_tangent.add(column,i)
    for i,v in enumerate(normals):
        assert full_tangent.add(P.sparse_column(v),25+i)[0]
    assert len(full_tangent) == 26

    image = L.Span()
    ambient = L.Span()
    for i,b in enumerate(P.B):
        image.add(P.sparse_column(P.linearized(q,b)),i)
        ambient.add(P.sparse_column(b),i)
    assert len(image) == 225 and len(ambient) == 252
    extra = None
    for relation in sorted(image.relations,key=lambda row:(len(row),tuple(row))):
        row = L.primitive(relation)
        v = from_B(row)
        if full_tangent.add(P.sparse_column(v),29)[0]:
            extra = row
            normals.append(v)
            break
    assert extra is not None and len(full_tangent) == 27
    obstruction_rows = {}
    for i,j in combinations_with_replacement(range(5),2):
        residual,_ = image.solve(P.sparse_column(P.linearized(normals[i],normals[j])))
        if i < 4:
            assert not residual
        else:
            assert j == 4 and residual
            obstruction_rows = residual

    # Reconstruct the entire fixed space, not only the chosen family.
    fixed_action = L.Span()
    for i in ambient.selected:
        column = {(j,r):c for j,a in enumerate(stabilizer)
                  for r,c in P.sparse_column(P.lie_derivative(a,P.B[i])).items()}
        fixed_action.add(column,i)
    assert len(fixed_action) == 204 and len(fixed_action.relations) == 48
    fixed_basis = [from_B(L.primitive(row)) for row in fixed_action.relations]
    assert L.rank([P.sparse_column(v) for v in fixed_basis]) == 48
    fixed_J = [P.sparse_column(P.linearized(q,v)) for v in fixed_basis]
    assert L.rank(fixed_J) == 32
    normalizer = [P.vf(*ij) for ij in NORMALIZER_ROOTS]+P.vectors[-4:]
    fixed_orbit = [P.sparse_column(P.lie_derivative(v,q)) for v in normalizer]
    assert L.rank(fixed_orbit) == 11
    fixed_orbit.append(P.sparse_column(q))
    assert L.rank(fixed_orbit) == 12
    assert L.rank(fixed_orbit+[P.sparse_column(v) for v in normals[:4]]) == 16

    # Every full normal class is invariant, although only four of the five
    # admit fixed tangent representatives.  This prevents a false capture
    # argument using exactness of invariants for the unipotent stabilizer.
    orbit_span = L.Span()
    for i,column in enumerate(orbit_H):
        orbit_span.add(column,i)
    assert all(not orbit_span.solve(P.sparse_column(P.lie_derivative(a,v)))[0]
               for a in stabilizer for v in normals)

    matrices = []
    for i,j in STABILIZER_ROOTS:
        a = S.zeros(5)
        a[i,j] = 1
        matrices.append(a)
    assert all(a*b == S.zeros(5) for a in matrices for b in matrices)
    assert S.Matrix.hstack(*matrices).rank() == 2
    assert 5-S.Matrix.vstack(*matrices).rank() == 3

    samples = []
    for values in [(0,0,0,0),(1,2,3,5)]:
        value = evaluate(terms,values)
        directions = [P.sparse_column(evaluate(terms,values,i)) for i in range(4)]
        g_columns = orbit_columns(value)
        h_columns = g_columns+[P.sparse_column(value)]
        tangent_dimension = 252-L.rank([P.sparse_column(P.linearized(value,b)) for b in P.B])
        result = {
            'parameters':list(values),
            'G_orbit_dimension':L.rank(g_columns),
            'H_orbit_dimension':L.rank(h_columns),
            'orbit_plus_family_differential_rank':L.rank(h_columns+directions),
            'full_tangent_dimension':tangent_dimension,
            'rank_six_witness':L.numeric_rank_witness(value),
        }
        assert (result['G_orbit_dimension'],result['H_orbit_dimension'],
                result['orbit_plus_family_differential_rank'],tangent_dimension) == (21,22,26,27)
        assert result['rank_six_witness']['rank_lower_bound'] == 6
        samples.append(result)

    return {
        'schema_version':1,'date':'2026-12-06','version':'v0.11',
        'field':'Q','component_dimension':26,
        'component_name':'C_(26,Ga^3,2)^(2,3)',
        'base_B':encode_B(BASE_B),
        'family_terms_B':[[list(m),encode_B(row)] for m,row in sorted(TERMS_B.items())],
        'family_degree':3,'full_Jacobi_zero_monomial_count':36,
        'source_positive_line_parameter':'1/930',
        'source_conjugation_matrix':[[str(c) for c in row] for row in CONJUGATOR],
        'second_standard_boundary_point_cocharacter_weights':sorted(weight_terms),
        'second_standard_boundary_point_limit_is_sigma':True,
        'contains_whole_half_eighteen_dimensional_orbit_closure':True,
        'base_full_Jacobi_rank':225,'base_full_tangent_dimension':27,
        'base_G_orbit_dimension':21,'base_H_orbit_dimension':22,
        'four_family_directions_independent_modulo_H_orbit':True,
        'fifth_normal_B':encode_B(extra),
        'full_quadratic_obstruction_ideal':'(d^2)',
        'square_nonzero_coefficient_count':len(obstruction_rows),
        'base_full_local_dimension':26,
        'common_stabilizer_one_based_roots':[[i+1,j+1] for i,j in STABILIZER_ROOTS],
        'generic_stabilizer_identity_component':'Ga^3',
        'generic_G_orbit_dimension':21,'generic_H_orbit_dimension':22,
        'generic_stabilizer_total_image_dimension':2,
        'generic_stabilizer_common_kernel_dimension':3,
        'generic_Poisson_rank':6,
        'whole_fixed_bivector_space_dimension':48,
        'fixed_Jacobi_rank':32,'fixed_tangent_dimension':16,
        'normalizer_G_orbit_dimension':11,'normalizer_H_orbit_dimension':12,
        'fixed_Poisson_scheme_smooth_at_base_dimension':16,
        'fixed_tangent_image_in_full_normal_dimension':4,
        'full_normal_dimension':5,'all_full_normal_classes_stabilizer_invariant':True,
        'samples':samples,
        'first_second_component_separation':separation_certificate(),
        'full_formal_structure_companion':'verify_mixed_pj_half_two_thickness.py',
        'full_formal_structure_proved_by_this_script_alone':False,
    }


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write-certificate',action='store_true')
    args = parser.parse_args()
    result = json.loads(json.dumps(compute(),default=str))
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS: component C_(26,Ga^3,2)^(2,3), distinct from the first boundary component')
