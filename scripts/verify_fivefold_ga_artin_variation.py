#!/usr/bin/env python3
"""Certify nonzero ungraded Kodaira--Spencer class of the length-ten Ga algebra.

2026-12-10 / v0.58. The input is the exact rational relation matrix already
certified by verify_fivefold_qstar_negative_local.py. This verifier computes
its a derivative, all eight weight-zero infinitesimal coordinate changes,
and ranks over Q. Small finite-field minors independently witness the lower
bounds; the upper bound seven follows from the exact weighted Euler identity.
No claim about special a values or full isomorphism classification is made.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT/'certificates/fivefold_qstar_negative_local.json'
CERTIFICATE = ROOT/'certificates/fivefold_ga_artin_variation.json'
a,x,y,z = S.symbols('a x y z')
MONOMIALS = [x*z,y*z,x**3,x*x*y,x*y*y,y**3]
CHANGES = [(x,0,0),(y,0,0),(0,x,0),(0,y,0),
           (0,0,z),(0,0,x*x),(0,0,x*y),(0,0,y*y)]


def specialize(c, value, derivative=False):
    n,d = S.fraction(c)
    n,d = S.Poly(n,a),S.Poly(d,a)
    nv,dv = n.eval(value),d.eval(value)
    assert dv != 0
    if derivative:
        return S.cancel((n.diff().eval(value)*dv-nv*d.diff().eval(value))/dv**2)
    return nv/dv


def modular_matrix(matrix, prime):
    out=[]
    for row in matrix.tolist():
        values=[]
        for c in row:
            assert c.q % prime
            values.append((int(c.p)%prime)*pow(int(c.q)%prime,-1,prime)%prime)
        out.append(values)
    return S.Matrix(out)


def witness(matrix, rank, prime):
    mod=modular_matrix(matrix,prime)
    # Rational pivot selection is only a convenient selection algorithm.
    # The displayed minor is then checked directly modulo the prime.
    columns=list(matrix.rref()[1])
    assert len(columns)==rank
    rows=list(matrix[:,columns].T.rref()[1])
    assert len(rows)==rank
    value=int(mod.extract(rows,columns).det())%prime
    assert value
    return {'rows_zero_based':rows,'columns_zero_based':columns,
            'determinant_mod_prime':value}


def at_point(matrix, value):
    m=S.Matrix([[specialize(c,value) for c in row] for row in matrix])
    dm=S.Matrix([[specialize(c,value,True) for c in row] for row in matrix])
    assert m[:,:3]==S.eye(3) and dm[:,:3]==S.zeros(3)
    relations=[sum(c*u for c,u in zip(row,MONOMIALS)) for row in m.tolist()]

    def reduce_weight_three(poly):
        p=S.Poly(S.expand(poly),x,y,z)
        assert all(i+j+2*k==3 for i,j,k in p.monoms()) or p.is_zero
        co=S.Matrix(1,6,[p.coeff_monomial(u) for u in MONOMIALS])
        co=co-co[:,:3]*m
        assert co[:,:3]==S.zeros(1,3)
        return list(co[:,3:])

    columns=[]
    for changes in CHANGES:
        column=[]
        for relation in relations:
            column+=reduce_weight_three(sum(S.diff(relation,v)*w
                                            for v,w in zip((x,y,z),changes)))
        columns.append(S.Matrix(column))
    tangent=S.Matrix.hstack(*columns)
    velocity=dm[:,3:].reshape(9,1)
    augmented=tangent.row_join(velocity)
    euler=S.Matrix([1,0,0,1,2,0,0,0])
    assert tangent*euler==S.zeros(9,1)
    assert tangent.rank()==7 and augmented.rank()==8
    annihilators=tangent.T.nullspace()
    assert len(annihilators)==2
    nonzero=[v for v in annihilators if (v.T*velocity)[0]!=0]
    assert nonzero
    p=1009
    return {'parameter':str(value),'base_relation_matrix_sha256':
                sha256(str(m).encode()).hexdigest(),
            'all_denominators_nonzero_at_parameter':True,
            'coordinate_change_columns':[[str(v) for v in ch] for ch in CHANGES],
            'quotient_basis':['x^2*y','x*y^2','y^3'],
            'row_order':'R0 basis coefficients, R1 basis coefficients, R2 basis coefficients',
            'coordinate_change_matrix_mod_prime':modular_matrix(tangent,p).tolist(),
            'parameter_velocity_mod_prime':list(modular_matrix(velocity,p)),
            'prime':p,
            'weighted_Euler_kernel':[1,0,0,1,2,0,0,0],
            'exact_Q_coordinate_change_rank':7,'exact_Q_augmented_rank':8,
            'rank_seven_minor':witness(tangent,7,p),
            'rank_eight_minor':witness(augmented,8,p),
            'exact_Q_left_annihilator': [str(c) for c in nonzero[0]],
            'annihilator_on_parameter_velocity':str((nonzero[0].T*velocity)[0]),
            'nonzero_ungraded_Kodaira_Spencer_class':True}


def full_ungraded_audit(matrix):
    """An independent calculation using all30 changes and all12 relators."""
    relations=list(S.Matrix(matrix)*S.Matrix(MONOMIALS))
    quartics=[x**4,x**3*y,x*x*y*y,x*y**3,y**4,x*x*z,x*y*z,y*y*z,z*z]
    specialized=[S.cancel(f.subs(a,2)) for f in relations]+quartics
    # Symbolic differentiation is independent of specialize's quotient rule.
    velocity_relations=[S.cancel(S.diff(f,a).subs(a,2)) for f in relations]+[S.Integer(0)]*9
    basis=[S.Integer(1),x,y,x*x,x*y,y*y,z,x*x*y,x*y*y,y**3]
    replacement={u:-relations[i].subs(a,2)+u for i,u in enumerate(MONOMIALS[:3])}

    def reduce(poly):
        out=0
        for (i,j,k),co in S.Poly(S.expand(poly),x,y,z).terms():
            if i+j+2*k>=4:
                continue
            u=x**i*y**j*z**k
            out+=co*replacement.get(u,u)
        p=S.Poly(S.expand(out),x,y,z)
        return [p.coeff_monomial(u) for u in basis]

    columns=[S.Matrix(sum([reduce(S.diff(r,variable)*f) for r in specialized],[]))
             for variable in (x,y,z) for f in basis]
    tangent=S.Matrix.hstack(*columns)
    velocity=S.Matrix(sum([reduce(r) for r in velocity_relations],[]))
    assert tangent.shape==(120,30)
    assert tangent.rank()==12 and tangent.row_join(velocity).rank()==13
    return {'all_30_ungraded_generator_substitutions_used':True,
            'all_three_weight_three_and_nine_weight_four_relations_used':True,
            'basis':list(map(str,basis)),'matrix_shape':[120,30],
            'coordinate_change_rank_over_Q':12,'augmented_rank_over_Q':13,
            'coefficient_derivative_method':'independent symbolic differentiation at a=2'}


def compute():
    raw=INPUT.read_bytes()
    data=json.loads(raw)
    assert data['finite_free_rank_over_C_power_series_15']==10
    assert data['weights_xyz']==[1,1,2]
    matrix=[[S.sympify(c,locals={'a':a}) for c in row]
            for row in data['relative_elimination']['weight_three_relation_matrix']]
    assert len(matrix)==3 and all(len(row)==6 for row in matrix)
    results=[at_point(matrix,S.Integer(v)) for v in (2,3)]
    # Normalize all SymPy integers before writing or comparing the certificate.
    result={'date':'2026-12-10','version':'v0.58',
            'input_certificate':str(INPUT.relative_to(ROOT)),
            'input_certificate_sha256':sha256(raw).hexdigest(),
            'input_producer':'scripts/verify_fivefold_qstar_negative_local.py',
            'scope':'relative length-ten Artin family; full Poisson conclusion uses the existing local-ring theorem on its open U',
            'samples':results,
            'independent_full_ungraded_audit':full_ungraded_audit(matrix),
            'formal_nontriviality_at_a2':True,
            'generic_nonisotriviality':True,
            'ungraded_coordinate_changes_handled':'project arbitrary first-order substitutions to weight zero in the homogeneous quotient',
            'generic_full_completed_ring_not_product_with_fixed_Artin_algebra':True,
            'abstract_product_argument':'straighten any coefficient-ring lift inside a putative product by a triangular formal automorphism, then use the nonzero relative first-order class',
            'a3_used_as_full_Poisson_open_membership_certificate':False,
            'all_parameter_isomorphism_classification_claimed':False,
            'special_parameter_or_bstar_completion_claimed':False}
    return json.loads(json.dumps(result,default=lambda v:int(v)))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.loads(CERTIFICATE.read_text())==result
    print('PASS fivefold_ga_artin_variation: exact coordinate-change rank 7, augmented rank 8; nonzero ungraded KS at a=2')


if __name__=='__main__':
    main()
