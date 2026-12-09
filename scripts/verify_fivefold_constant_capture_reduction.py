#!/usr/bin/env python3
"""The prime ideal, normalization and conductor of the constant capture locus.

All polynomial calculations are exact over QQ.  Geometric finiteness,
normality, the reverse conductor inclusion and the local depth calculation
are proved in fivefold-constant-capture-reduction.tex.  This is not a
primary decomposition of the full Poisson scheme.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import sympy as S

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates/fivefold_constant_capture_reduction.json'


def zero(f):
    assert S.expand(f) == 0


def primitive(f, variables):
    return S.Poly(f, *variables, domain=S.QQ).primitive()[1].as_expr()


def hilbert_numerator(groebner):
    """Inclusion-exclusion of the union of monomial principal ideals."""
    t = S.Symbol('t')
    leading = [p.LM(order=groebner.order).exponents for p in groebner.polys]
    answer = 0
    for mask in range(1 << len(leading)):
        chosen = [leading[i] for i in range(len(leading)) if mask >> i & 1]
        degree = sum(map(max, zip(*chosen))) if chosen else 0
        answer += (-1) ** len(chosen) * t ** degree
    return S.expand(answer), leading


def compute():
    z = S.symbols('a0 b0 c0 a1 b1 c1 a2 b2 c2')
    d = S.symbols('d0:3')
    M = S.Matrix(3, 3, lambda i, j: z[3*j+i])
    conic = S.Matrix([[0, 0, 1], [0, -2, 0], [1, 0, 0]])
    gram = M.adjugate() * conic * M.adjugate().T
    generators = [M.det()] + [primitive(gram[i,j], z)
                              for i in range(3) for j in range(i,3)]
    GA = S.groebner(generators, *z, order='grevlex', domain=S.QQ)
    assert len(GA.polys) == 8

    # The 2 x 6 rank-one presentation of the normalization.
    T = S.Matrix(2, 6, lambda i, j:
        (z[3*(j//2)] if j % 2 == 0 else (z[3*(j//2)+1]+d[j//2])/2)
        if i == 0 else
        ((z[3*(j//2)+1]-d[j//2])/2 if j % 2 == 0 else z[3*(j//2)+2]))
    minors = [primitive(T[:,[i,j]].det(), d+z)
              for i,j in combinations(range(6), 2)]
    GB = S.groebner(minors, *d, *z, order='lex', domain=S.QQ)
    eliminated = [p.as_expr() for p in GB.polys
                  if not any(p.as_expr().has(v) for v in d)]
    assert len(GB.polys) == 35 and len(eliminated) == 8
    assert all(GA.reduce(p)[1] == 0 for p in eliminated)
    assert all(GB.reduce(p)[1] == 0 for p in generators)

    # Independently check the displayed generating relations by parametrizing.
    s, t = S.symbols('s t')
    u, v = S.symbols('u0:3'), S.symbols('v0:3')
    parametrization = {}
    for i in range(3):
        parametrization.update({z[3*i]:s*u[i], z[3*i+1]:s*v[i]+t*u[i],
                                z[3*i+2]:t*v[i], d[i]:s*v[i]-t*u[i]})
    for f in generators + minors:
        zero(f.subs(parametrization, simultaneous=True))
    product_relations = []
    for i in range(3):
        for j in range(i,3):
            relation = d[i]*d[j]-z[3*i+1]*z[3*j+1] + 2*(
                z[3*i]*z[3*j+2]+z[3*j]*z[3*i+2])
            zero(relation.subs(parametrization, simultaneous=True))
            assert GB.reduce(relation)[1] == 0
            product_relations.append(str(relation))

    # Every minor times every added generator belongs to the same ideal in A.
    conductor_identities = []
    for i,j in combinations(range(3),2):
        P = z[3*i]*z[3*j+1]-z[3*i+1]*z[3*j]
        Q = z[3*i]*z[3*j+2]-z[3*i+2]*z[3*j]
        R = z[3*i+1]*z[3*j+2]-z[3*i+2]*z[3*j+1]
        for k in range(3):
            identities = [P*d[k]-z[3*k+1]*P+2*z[3*k]*Q,
                          Q*d[k]-z[3*k+2]*P+z[3*k]*R,
                          R*d[k]-2*z[3*k+2]*Q+z[3*k+1]*R]
            for f in identities:
                zero(f.subs(parametrization, simultaneous=True))
                assert GB.reduce(f)[1] == 0
                conductor_identities.append(str(f))

    numerator, leading = hilbert_numerator(GA)
    tt = S.Symbol('t')
    h = 1+2*tt+3*tt**2+3*tt**3-3*tt**4
    zero(numerator-(1-tt)**2*h)
    assert h.subs(tt,1) == 6

    # On the horizontal semisimple slice, the reduced capture locus consists
    # of exactly two transverse 2-planes.  These are full equations of A*,
    # not merely pointwise vanishing tests or a first-order approximation.
    x,y,zz,w = S.symbols('x y z w')
    slice_M = S.Matrix([[0,-y,x],[1,-zz,y],[0,-w,zz]])
    substitution = dict(zip(z, [slice_M[i,j] for j in range(3) for i in range(3)]))
    slice_GB = S.groebner([p.subs(substitution, simultaneous=True)
                          for p in generators], x,y,zz,w, domain=S.QQ)
    assert list(slice_GB) == [x*zz,x*w,y*zz,y*w]
    cross = S.groebner([x*zz,x*w,y*zz,y*w], x,y,zz,w, order='grevlex')
    cross_num, _ = hilbert_numerator(cross)
    zero(cross_num-(1-tt)**2*(1+2*tt-tt**2))
    # Six smooth factors produce the completed local dimension eight.
    assert (1+2*tt-tt**2).subs(tt,1) == 2

    return {
        'date':'2026-12-10', 'version':'v0.49',
        'coefficient_order':list(map(str,z)),
        'matrix_M':[[str(p) for p in M.row(i)] for i in range(3)],
        'prime_ideal_generators':list(map(str,generators)),
        'grevlex_groebner_basis':list(map(str,GA)),
        'leading_exponents':leading,
        'normalization_matrix':[[str(p) for p in T.row(i)] for i in range(2)],
        'normalization_elimination':{
            'variable_order':list(map(str,d+z)), 'groebner_basis_count':35,
            'elimination_basis_count':8,
            'both_ideal_inclusions_verified':True,
            'elimination_basis':list(map(str,eliminated))},
        'normalization_module_generators':['1','d0','d1','d2'],
        'product_relations':product_relations,
        'conductor':'I2(M) in both A and its normalization',
        'conductor_product_identities_verified':len(conductor_identities),
        'hilbert_series_including_J':str(h)+'/(1-t)^8',
        'dimension':8, 'degree':6,
        'reduced_singular_locus':'rank(M)<=1', 'singular_locus_dimension':6,
        'qstar_full_local_ideal':list(map(str,slice_GB)),
        'qstar_smooth_factors':6, 'qstar_local_dimension':8,
        'qstar_depth':7, 'qstar_multiplicity':2,
        'proofs_in_manuscript':[
            'rank-one Segre ring is normal',
            'finite birational normalization from integral added generators',
            'reverse conductor inclusion at the generic rank-one matrix',
            'exact singular support',
            'etale semisimple normalization and full completed local ring',
            'depth from the two-plane fiber-product exact sequence'],
        'scope':'The reduced constant capture locus A*, not the full Poisson scheme.',
        'formal_proof_assistant_used':False,
        'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest()}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = compute()
    # JSON converts tuples to lists, so compare after the same serialization.
    result = json.loads(json.dumps(result, ensure_ascii=False))
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: constant capture prime ideal, Segre normalization, conductor identities and full local two-plane ring.')


if __name__ == '__main__':
    main()
