#!/usr/bin/env python3
"""Two affine-linear rank-four components with full square-zero normal rings.

All 56 Jacobi directions are retained.  At each of two explicit linear
Poisson tensors the G orbit has dimension seven, the full tangent space
has dimension nine, and the complete normal quadratic obstruction space
is Sym^2 of the two-dimensional normal space.  Formal elimination and
Nakayama, proved in the companion paper, give the full local ring.

The modular vector also provides exact finite equations for all four
normalized affine strata.  Their minimal-prime decomposition and the
exhaustiveness of all affine components are not claimed.
"""
from argparse import ArgumentParser
from flint import fmpq as Q
from itertools import combinations_with_replacement
from pathlib import Path
import json

import verify_intrinsic_fourfold as F
import verify_fourfold_residual as R

L, P = F.L, F.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT / 'certificates' / 'fourfold_affine_components.json'
LINEAR = [10,17,19,20,25,32,34,35,39,40,41,43,48,50,51,52]
CONSTANT = [42,44,45,53,54,55]
ORIGIN = {41:Q(1,3),52:Q(-1,3)}
SIMPLE_DIRECTIONS = [
    {20:1}, {34:1,25:-1}, {35:1,19:-1,10:1},
    {48:1}, {50:1,32:-1,39:1}, {51:1,17:1},
]
POINTS = {
    'double_Pfaffian_normal': [Q(-1,8),Q(-1,24),Q(1,24),Q(-1,8),Q(-1,24),Q(-1,8)],
    'cube_Pfaffian_normal': [Q(7,40),Q(-1,120),Q(-1,40),Q(7,40),Q(1,40),Q(-11,120)],
}


def degree(q):
    return max((sum(m) for row in q for m in row),default=-1)


def divergence(q):
    result=[]
    for i in range(4):
        row={}
        for j in range(4):L.accumulate(row,P.diff(P.entry(q,j,i),j),1)
        result.append(row)
    return result+[{},{}]


def constant_vector(v):
    return [{P.Z:Q(a)} if a else {} for a in v]+[{},{}]


def expanded_parameter_equations(polys):
    """First polynomial is the fixed affine origin, not a variable."""
    result=[]
    for row in L.reduced_rows(F.coefficient_equations(polys)):
        new={}
        for (i,j),a in row.items():
            monomial=tuple(k-1 for k in (i,j) if k)
            L.accumulate(new,{monomial:Q(a)},1)
        if new:result.append(new)
    return L.reduced_rows(result)


def modular_models(basis):
    results=[]
    expected={'zero':(18,14),'cube':(13,9),'double':(12,8),'simple':(12,9)}
    for name,v in [('zero',[0,0,0,0]),('cube',[1,0,0,0]),
                   ('double',[0,1,0,0]),('simple',[1,0,0,1])]:
        field=constant_vector(v)
        div_matrix=L.Span()
        for i in LINEAR:
            div_matrix.add({j:row[P.Z] for j,row in enumerate(divergence(basis[i])) if row},i)
        rem,origin=div_matrix.solve({j:Q(a) for j,a in enumerate(v) if a})
        assert not rem and len(div_matrix)==4
        first_rows=div_matrix.relations+[{i:Q(1)} for i in CONSTANT]
        first_polys=[F.linear_combination(basis,row) for row in [origin]+first_rows]
        jacobi=expanded_parameter_equations(first_polys)
        jacobi_span=L.Span()
        for i,row in enumerate(jacobi):jacobi_span.add(row,i)
        # The BV divergence identity implies L_{D(pi)} pi = 0.  Confirm
        # scheme-theoretically that every such linear constraint is a
        # rational linear combination of the full Jacobi coefficients.
        lie_rows={}
        for i,q in enumerate(first_polys):
            for target,a in P.sparse_column(P.lie_derivative(field,q)).items():
                lie_rows.setdefault(target,{})[() if i==0 else (i-1,)]=a
        assert all(not jacobi_span.solve(row)[0] for row in lie_rows.values())
        matrix=L.Span()
        for i in LINEAR:
            column={('d',j):row[P.Z] for j,row in enumerate(divergence(basis[i])) if row}
            for k,a in P.sparse_column(P.lie_derivative(field,basis[i])).items():column['l',k]=a
            matrix.add(column,i)
        rem,origin=matrix.solve({('d',j):Q(a) for j,a in enumerate(v) if a})
        assert not rem
        rows=matrix.relations+[{i:Q(1)} for i in CONSTANT]
        polys=[F.linear_combination(basis,row) for row in [origin]+rows]
        equations=expanded_parameter_equations(polys)
        assert (len(rows),len(equations))==expected[name]
        if name=='simple':
            assert origin==ORIGIN and rows[:-6]==SIMPLE_DIRECTIONS
        results.append({'modular_type':name,'normalized_modular_vector':v,
                        'origin_Euler_coordinates':F.encode(origin),
                        'free_direction_Euler_coordinates':[F.encode(row) for row in rows],
                        'free_variable_count':len(rows),'full_Jacobi_generator_count':len(equations),
                        'full_Jacobi_generators':[F.encode(row) for row in equations],
                        'modular_invariance_is_in_full_Jacobi_ideal':True})
    return results


def reflection(q):
    """Pullback by (a,b,c,d) -> (d,c,b,a), in the actual Levi group."""
    permutation=[3,2,1,0,4,5]
    result=F.zero()
    for i,j in F.PAIRS:
        row={}
        for m,a in P.entry(q,permutation[i],permutation[j]).items():
            mm=tuple(m[permutation[k]] for k in range(6))
            L.accumulate(row,{mm:a},1)
        result[P.pairs.index((i,j))]=row
    return result


def compute():
    basis,coords,fields=F.model()
    assert [i for i,q in enumerate(basis) if degree(q)==1]==LINEAR
    assert [i for i,q in enumerate(basis) if degree(q)==0]==CONSTANT
    data=[]
    a,b,c,d=[P.variable(i) for i in range(4)]
    for name,parameters in POINTS.items():
        row=dict(ORIGIN)
        for value,direction in zip(parameters,SIMPLE_DIRECTIONS):L.accumulate(row,direction,value)
        q=F.linear_combination(basis,row)
        assert degree(q)==1 and not any(P.linearized(q,q))
        assert divergence(q)==constant_vector([1,0,0,1])
        image=L.Span()
        for i,v in enumerate(basis):image.add(P.sparse_column(P.linearized(q,v)),i)
        assert len(image)==47 and len(image.relations)==9
        orbit=L.Span()
        for i,field in enumerate(fields):orbit.add(P.sparse_column(P.lie_derivative(field,q)),i)
        assert len(orbit)==7 and orbit.relations==[{3:Q(1),0:Q(1)}]
        assert not orbit.add(P.sparse_column(q),8)[0]
        assert P.lie_derivative(fields[7],q)==P.badd(F.zero(),q,-5)
        normal=[];normal_rows=[]
        for kernel in image.relations:
            n=F.linear_combination(basis,kernel)
            if orbit.add(P.sparse_column(n),9+len(normal))[0]:
                normal.append(n);normal_rows.append(kernel)
        assert len(normal)==2 and len(orbit)==9
        obstructions={}
        for i,j in combinations_with_replacement(range(2),2):
            remainder,_=image.solve(P.sparse_column(P.linearized(normal[i],normal[j])))
            for target,value in remainder.items():
                obstructions.setdefault(target,{})[i,j]=value*(1 if i==j else 2)
        obstruction_basis=L.reduced_rows(list(obstructions.values()))
        assert obstruction_basis==[{(0,0):Q(1)},{(0,1):Q(1)},{(1,1):Q(1)}]
        assert reflection(q)==q
        if name.startswith('double'):
            ell=P.add(P.add(P.add(a,b),c,-1),d,-1);factor=Q(-1,48)
            binary_coefficients=[1,1,-1,-1]
        else:
            ell=P.add(P.add(P.add(a,b,-3),c,3),d,-1);factor=Q(-1,240)
            binary_coefficients=[1,-3,3,-1]
        assert R.pfaffian(q)=={m:factor*v for m,v in P.mul(ell,ell).items()}
        translations=L.Span()
        for i,field in enumerate(fields[:4]):translations.add(P.sparse_column(P.lie_derivative(field,q)),i)
        assert len(translations)==3 and translations.relations==[{3:Q(1),0:Q(1)}]
        # Rotation diag(1,omega,omega^2,1) fixes the modular vector.
        # The Pfaffian normal is not proportional to its image for either
        # nontrivial cube root: a and d coefficients fix the proportionality
        # scalar, while the nonzero b coefficient forces omega=1.
        assert binary_coefficients[0] and binary_coefficients[1] and binary_coefficients[3]
        data.append({'name':name,'parameters':list(map(str,parameters)),
                     'Euler_coordinates':F.encode(row),'full_Jacobi_rank':len(image),
                     'full_tangent_dimension':9,'G_orbit_dimension':7,'H_orbit_dimension':7,
                     'G_stabilizer_Lie_basis':[[[0,'1'],[3,'1']]],
                     'image_Euler_indices':image.selected,
                     'full_two_normal_directions':[F.encode(r) for r in normal_rows],
                     'full_normal_quadratic_obstructions':[F.encode(r) for r in obstruction_basis],
                     'full_Pfaffian':F.encode(R.pfaffian(q)),
                     'Pfaffian_normal_binary_cubic':binary_coefficients,
                     'reversal_fixes_point':True,
                     'completed_local_ring':'C[[u1,...,u7,x,y]]/(x^2,x*y,y^2)',
                     'transverse_Hilbert_function':[1,2],
                     'generic_multiplicity':3,'unique_component_through_point':True,
                     'general_G_stabilizer':'Ga x mu2','general_isomorphism_classes':1})
    return {'date':'2026-12-07','version':'v0.20','field':'Q',
            'linear_Euler_indices':LINEAR,'constant_Euler_indices':CONSTANT,
            'modular_affine_models':modular_models(basis),
            'components':data,'new_full_component_dimensions':[7,7],
            'full_affine_component_exhaustiveness':False}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text()),'certificate mismatch'
    print('PASS: two affine rank-four components; full square-zero normal rings of length three; exact modular strata.')
