#!/usr/bin/env python3
"""Explicit L/V curves in the entire Q000 positive fibre.

Normalize evaluation constants to Q000, remove the three orbit directions
by the exact finite exponential of quadratic vector fields, and read all
25 normal coordinates.  Reconstruct and evaluate all 127 positive-fibre
equations over Q or Q(sqrt(7)).  The resulting points meet x19 != 0;
no component correspondence is inferred merely from these points.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import math
import flint
import sympy as S
import verify_fivefold_constant_core as K
import verify_fivefold_cubic_obstructions as C
import verify_fivefold_positive_model as M
import verify_fivefold_rho_leaves as R

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_component_directions.json'
P=C.P


def simplify(tensor):
    return [{m:S.expand(v) for m,v in row.items() if S.expand(v)!=0} for row in tensor]


def symbolic_solve(span,column):
    """Extend an exact Q elimination to the displayed algebraic field."""
    vector={k:S.sympify(v) for k,v in column.items() if v};lift={}
    for key,(row,coefficients) in sorted(span.pivots.items()):
        scalar=vector.get(key,0)
        if not scalar:continue
        for k,v in row.items():
            value=S.expand(vector.get(k,0)-scalar*S.Rational(str(v)))
            if value:vector[k]=value
            elif k in vector:del vector[k]
        for k,v in coefficients.items():
            lift[k]=S.expand(lift.get(k,0)+scalar*S.Rational(str(v)))
    return vector,{k:v for k,v in lift.items() if v}


def compute():
    E,weights,Q,D,N1,N2=C.local_basis()
    _,_,_,lie=C.C.chart_model()
    a,b,c,d,e=variables=S.symbols('a b c d e')
    origin=dict.fromkeys(variables,0)
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    def polynomial(row):
        return sum((S.Rational(str(v))*S.prod(x**n for x,n in zip(variables,m[:5]))
                    for m,v in row.items()),S.Integer(0))
    def matrix(tensor):
        value=S.zeros(5)
        for (i,j),row in zip(P.pairs,tensor):
            if j<5:value[i,j],value[j,i]=polynomial(row),-polynomial(row)
        return value
    def linear_vector(value):
        return S.Matrix([S.diff(value[i,j],x).subs(origin)
                         for i,j in pairs for x in variables])
    quadratic_lie=[5,6,7]
    orbit=[matrix(P.lie_derivative(lie[j],Q[0])) for j in quadratic_lie]
    normal=[matrix(C.V.combine(row,E)) for row in N1]
    basis=S.Matrix.hstack(*map(linear_vector,orbit+normal))
    selected=basis.T.rref()[1]
    assert len(selected)==25
    inverse=basis[list(selected),:].inv()
    coordinates=C.L.Span()
    for i,tensor in enumerate(E):coordinates.add(P.sparse_column(tensor),i)
    source=K.read('fivefold_one_stabilizers')
    records=[];points=[]
    for name,chosen,small,torus,scale in [
        ('flat',{a:1,b:1,c:1,d:1,e:0},S.Matrix([[2,-1],[-1,1]]),
         S.diag(S.Rational(1,2),1,2,1,2),S.Rational(1,2)),
        ('veronese',{a:1,b:0,c:1,d:1,e:2*S.sqrt(7)},
         S.Matrix([[S.Rational(1,2),S.Rational(1,2)],
                   [S.Rational(1,2),-S.Rational(1,2)]]),
         S.diag(1,1,1,-4/S.sqrt(7),-4/S.sqrt(7)),S.Integer(1))]:
        canonical=K.decode(source['representatives'][name]['canonical_Euler_coordinates'])
        chart_matrix=R.chart_matrix(canonical,E,variables)
        if name=='flat':
            chart_matrix/=S.sqrt(2)
            dilation=16*S.sqrt(2)/9
            chart_matrix=(chart_matrix.subs({x:dilation*x for x in variables},simultaneous=True)
                          /dilation**2).applyfunc(S.expand)
            assert chart_matrix[3,4]==-9*a-d*e
        else:dilation=S.Integer(1)
        transformation=K.linear_chart_GL2(small)
        evaluated=scale*transformation*chart_matrix.subs(chosen)*transformation.T
        shear,evaluated=K.mixed_shear(evaluated)
        transformation=torus*shear*transformation
        assert (torus*evaluated*torus.T).applyfunc(S.simplify)==K.standard_constant(0,0,0)
        inverse_coordinates=transformation.inv()*S.Matrix(variables)+S.Matrix([chosen[x] for x in variables])
        moved=(scale*transformation*chart_matrix.subs(dict(zip(variables,inverse_coordinates)),
                                                     simultaneous=True)*transformation.T).applyfunc(S.expand)
        first=linear_vector(moved)
        coefficients=(inverse*first[list(selected),:]).applyfunc(S.simplify)
        assert all(S.expand(v)==0 for v in basis*coefficients-first)
        tensor=[{m+(0,):v for m,v in S.Poly(moved[i,j],*variables).terms()}
                if j<5 else {} for i,j in P.pairs]
        tensor=simplify(tensor)
        field=[{} for _ in range(6)]
        for scalar,j in zip(coefficients[:3],quadratic_lie):
            field=[P.add(p,{m:S.Rational(str(v)) for m,v in row.items()},-scalar)
                   for p,row in zip(field,lie[j])]
        term=tensor;normalized=tensor
        for order in range(1,6):
            term=simplify(P.lie_derivative(field,term))
            if not any(term):break
            normalized=simplify(P.badd(normalized,term,S.Rational(1,math.factorial(order))))
        assert order==5 and not any(term)
        assert not any(simplify(P.linearized(normalized,normalized)))
        remainder,euler=symbolic_solve(coordinates,P.sparse_column(normalized));assert not remainder
        wanted={}
        for scalar,row in zip(coefficients[3:],N1):
            for i,v in row.items():wanted[i]=S.expand(wanted.get(i,0)+scalar*S.Rational(str(v)))
        actual={i:v for i,v in euler.items() if weights[i]==1}
        assert all(S.expand(actual.get(i,0)-wanted.get(i,0))==0 for i in set(actual)|set(wanted))
        assert all(normalized[k].get(P.Z,0)==Q[0][k].get(P.Z,0) for k in range(len(P.pairs)))
        y=[euler.get(i,0) for i in [95,98,117]]
        point=list(coefficients[3:])+y
        assert point[4]==0 and point[19]==S.Rational(1,4)

        # Reconstruct the full image-eliminated value from these coordinates.
        pieces={0:[{m:S.Rational(str(v)) for m,v in row.items()} for row in Q[0]]}
        for weight in range(1,5):
            tensor=[{} for _ in P.pairs]
            for scalar,row in zip(point,N1+N2):
                if C.C.C.degree(row,weights)==weight:
                    tensor=simplify(P.badd(tensor,C.V.combine(row,E),scalar))
            obstruction=P.linearized(pieces[0],tensor)
            for j in range(1,weight):
                obstruction=P.badd(obstruction,P.linearized(pieces[j],pieces[weight-j]),S.Rational(1,2))
            remainder,lift=symbolic_solve(D,P.sparse_column(simplify(obstruction)))
            assert not remainder
            for i,scalar in lift.items():tensor=simplify(P.badd(tensor,E[i],-scalar))
            pieces[weight]=tensor
        reconstructed=[{} for _ in P.pairs]
        for tensor in pieces.values():reconstructed=simplify(P.badd(reconstructed,tensor))
        assert not any(simplify(P.badd(reconstructed,normalized,-1)))
        points.append(point)
        records.append({'component':'C15_1L' if name=='flat' else 'C15_1V',
                        'canonical_source':'fivefold_one_stabilizers:representatives.'+name,
                        'canonical_chart_dilation':str(dilation),
                        'evaluation_point':[str(chosen[x]) for x in variables],
                        'total_linear_chart_transformation':K.matrix_encode(transformation),
                        'additional_Poisson_scalar':str(scale),
                        'orbit_coefficients_in_Lie_order_5_6_7':list(map(str,coefficients[:3])),
                        'normalizing_exponential':'exp(-epsilon*sum(orbit_j*Lie_j))',
                        'exponential_first_zero_iterate':order,
                        'x_coordinates':list(map(str,coefficients[3:])),
                        'y_coordinates':list(map(str,y)),
                        'normalized_all_Euler_coefficients':K.encode(euler),
                        'full_intrinsic_Jacobi_checked':True,
                        'image_elimination_reconstructed_exactly':True,
                        'all_zero_base_parameters_exactly_zero':True,
                        'whole_curve':'x(epsilon)=epsilon*x; y(epsilon)=epsilon^2*y',
                        'x4':str(point[4]),'x19':str(point[19]),
                        'component_of_positive_fibre_not_identified':True})

    # Directly evaluate the independently regenerated entire 127-equation ideal.
    model,ctx,equations=M.reconstruct()
    assert model==json.loads(M.CERTIFICATE.read_text())
    field=flint.fmpq_mpoly_ctx.get(('rho',));rho=field.gen(0)
    for point,record in zip(points,records):
        substitutions=[]
        for value in point:
            coefficient=S.expand(value).coeff(S.sqrt(7))
            constant=S.expand(value-coefficient*S.sqrt(7))
            assert coefficient.is_Rational and constant.is_Rational
            substitutions.append(field.constant(flint.fmpq(str(constant)))+
                                 flint.fmpq(str(coefficient))*rho)
        for polynomial in equations:
            value=polynomial.compose(*substitutions)
            reduced=[flint.fmpq(0),flint.fmpq(0)]
            for (power,),coefficient in value.to_dict().items():
                reduced[power%2]+=coefficient*7**(power//2)
            assert reduced==[0,0]
        record['direct_all_positive_equations_checked']=len(equations)
    return {'version':'v0.34','date':'2026-12-08',
            'quadratic_Lie_indices':quadratic_lie,
            'weight_one_tangent_basis_dimensions':[3,22],
            'weight_one_projection_selected_rows':list(selected),
            'positive_normal_basis_free_weight_two_Euler_indices':[95,98,117],
            'full_equations_by_weight':[3,49,64,11],
            'samples':records,
            'both_curves_meet_x19_open_and_avoid_x4_open':True,
            'full_component_decomposition_not_claimed':True,
            'formal_proof_assistant_not_used':True}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: exact L/V positive-fibre curves, orbit removal, and all 127 equations.')
