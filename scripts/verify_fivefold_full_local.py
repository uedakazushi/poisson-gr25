#!/usr/bin/env python3
"""Full intrinsic fivefold local models, over Q.

The constant-point model is a finite weighted elimination of ALL 126
directions, not a truncation.  Its equations are specified by four inverse
matrices and the intrinsic bracket; evaluate_model evaluates them exactly.
The radical-fixed-point calculation is only a quadratic obstruction bound.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as cwr
from pathlib import Path
import json
import shutil
import subprocess
import tempfile
from flint import fmpq, fmpq_mat
import verify_intrinsic_fivefold as V
import verify_mixed_pj_seventh_local as L

P = V.P
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates'/'fivefold_full_local.json'
CONSTANT_INDICES = [103,105,106,108,109,110,122,123,124,125]
CONSTANT_POINT = dict(zip(CONSTANT_INDICES,range(1,11)))
RADICAL_POINT = {26:1,103:-3,109:1,122:1}


def encode(row):
    return [[list(i) if isinstance(i,tuple) else i,str(a)]
            for i,a in sorted(row.items())]


def degree(row,weights):
    values = {weights[i] for i in row}
    assert len(values)==1
    return values.pop()


def lie_basis():
    return ([V.vector(m) for m in V.POSITIVE_ROOTS]
            +[V.vector({(j,i):a for (i,j),a in m.items()})
              for m in V.POSITIVE_ROOTS]
            +[V.vector({(2,j):1}) for j in [0,1,3,4]]
            +[V.vector({(i,i):a for i,a in enumerate(d)})
              for d in V.DIAGONALS])


def local_linear_data(q,E,coordinates):
    derivative = L.Span()
    for i,b in enumerate(E):
        derivative.add(V.restrict(P.linearized(q,b)),i)
    orbit_span,orbit,selected_lie = L.Span(),[],[]
    for j,v in enumerate(lie_basis()):
        remainder,row = coordinates.solve(V.restrict(P.lie_derivative(v,q)))
        assert not remainder
        if orbit_span.add(row,len(orbit))[0]:
            orbit.append(row);selected_lie.append(j)
    normal = []
    for row in derivative.relations:
        if orbit_span.add(row,len(orbit)+len(normal))[0]:normal.append(row)
    assert len(orbit)+len(normal)==126-len(derivative)
    return derivative,orbit,normal,selected_lie


def intrinsic_degrees(E):
    h=V.vector({(i,i):a for i,a in enumerate([2,2,2,-3,-3])})
    weights=[]
    for e in E:
        col=V.restrict(e);image=V.restrict(P.lie_derivative(h,e))
        key=next(iter(col));eigenvalue=F(str(image.get(key,0)))/F(str(col[key]))
        assert {k:F(str(a)) for k,a in image.items()}=={
            k:eigenvalue*F(str(a)) for k,a in col.items() if eigenvalue*a}
        assert ((eigenvalue+10)/5).denominator==1
        weights.append(int((eigenvalue+10)/5))
    assert Counter(weights)=={0:10,1:35,2:45,3:31,4:5}
    assert [i for i,w in enumerate(weights) if not w]==CONSTANT_INDICES
    return weights


def evaluate_model(E,D,normal,weights,z_values,positive_values):
    """Exact value of the full 28-variable model on its denominator open set.

    z has three weight-zero entries.  The other entries follow the stored
    normal order, with 22 of weight one and three of weight two.  The returned
    bivector has all 88 selected image equations eliminated identically.
    Its remaining Jacobi coefficients are the defining equations of the
    full transverse germ; no Taylor-order cutoff is used.
    """
    zero=[{i:F(str(a)) for i,a in r.items()} for r in normal if degree(r,weights)==0]
    positive=[{i:F(str(a)) for i,a in r.items()} for r in normal if degree(r,weights)>0]
    assert len(z_values)==3 and len(positive_values)==25
    q=V.combine(CONSTANT_POINT,E)
    for a,row in zip(z_values,zero):q=P.badd(q,V.combine(row,E),a)
    pieces={0:q}
    for s in range(1,5):
        n=[{} for _ in P.pairs]
        for a,row in zip(positive_values,positive):
            if degree(row,weights)==s:n=P.badd(n,V.combine(row,E),a)
        selected=[i for i in D.selected if weights[i]==s]
        matrix=[]
        for i in selected:
            _,c=D.solve(V.restrict(P.linearized(q,E[i])))
            matrix.append([fmpq(c.get(j,0)) for j in selected])
        A=fmpq_mat(matrix).transpose()
        source=V.restrict(P.linearized(q,n))
        for a in range(1,s):
            L.accumulate(source,V.restrict(P.linearized(pieces[a],pieces[s-a])),F(1,2))
        _,rho=D.solve(source)
        rhs=fmpq_mat([[fmpq(rho.get(i,0))] for i in selected])
        correction=A.solve(rhs)
        for j,i in enumerate(selected):n=P.badd(n,E[i],-F(str(correction[j,0])))
        pieces[s]=n
    total=[{} for _ in P.pairs]
    for b in pieces.values():total=P.badd(total,b)
    jacobi=V.restrict(P.linearized(total,total))
    remainder,rho=D.solve(jacobi)
    assert not rho
    return total,remainder


def constant_model(E,coordinates,weights):
    q=V.combine(CONSTANT_POINT,E)
    assert not V.restrict(P.linearized(q,q))
    point=[1,2,3,4,4,5]
    poisson_rank=L.rank([{i:P.evaluate(P.entry(q,i,j),point) for i in range(6)}
                         for j in range(6)])
    assert poisson_rank==4
    D,orbit,normal,selected_lie=local_linear_data(q,E,coordinates)
    assert len(D)==88 and len(orbit)==10 and len(normal)==28
    multiplicities=lambda rows:[Counter(degree(row,weights) for row in rows)[s]
                                for s in range(5)]
    assert multiplicities(D.relations)==[10,25,3,0,0]
    assert multiplicities(orbit)==[7,3,0,0,0]
    assert multiplicities(normal)==[3,22,3,0,0]
    targets={s:L.Span() for s in range(9)}
    for n,(i,j) in enumerate(cwr(range(126),2)):
        col=V.restrict(P.linearized(E[i],E[j]));s=weights[i]+weights[j]
        targets[s].add(col,n)
        _,rho=D.solve(col)
        assert all(weights[k]==s for k in rho)
    target_dimensions=[len(targets[s]) for s in range(9)]
    assert target_dimensions==[0,10,50,104,139,105,39,3,0]
    image_dimensions=[Counter(weights[i] for i in D.selected)[s] for s in range(9)]
    residual_dimensions=[a-b for a,b in zip(target_dimensions,image_dimensions)]
    assert residual_dimensions==[0,0,8,73,134,105,39,3,0]
    zero=[V.combine(r,E) for r in normal if degree(r,weights)==0]
    matrices=[]
    for s in range(1,5):
        selected=[i for i in D.selected if weights[i]==s]
        position={i:j for j,i in enumerate(selected)}
        entries=[]
        for j,i in enumerate(selected):
            _,c=D.solve(V.restrict(P.linearized(q,E[i])))
            assert c=={i:fmpq(1)}
            for a,z in enumerate(zero):
                _,c=D.solve(V.restrict(P.linearized(z,E[i])))
                assert set(c)<=set(selected)
                entries.extend([position[k],j,a,str(value)] for k,value in sorted(c.items()))
        matrices.append({'degree':s,'indices':selected,'linear_entries':entries,
                         'constant_matrix':'identity'})
    # One exact evaluation also checks the implementation of the finite
    # recursion, including the degree-three/four corrections and all brackets.
    total,remainder=evaluate_model(E,D,normal,weights,
        [F(1,101),F(1,103),F(1,107)],[F((i%5)-2,31) for i in range(25)])
    assert remainder  # This arbitrary parameter is not asserted to be Poisson.
    return {'point_Euler_coordinates':encode(CONSTANT_POINT),
            'all_126_degrees':weights,
            'tangent_dimension':38,'orbit_dimension':10,'normal_dimension':28,
            'Poisson_rank':poisson_rank,'rank_witness_point':point,
            'tangent_multiplicities':multiplicities(D.relations),
            'orbit_multiplicities':multiplicities(orbit),
            'normal_multiplicities':multiplicities(normal),
            'orbit_basis_Euler_coordinates':[encode(r) for r in orbit],
            'normal_basis_Euler_coordinates':[encode(r) for r in normal],
            'selected_lie_indices':selected_lie,
            'image_basis_Euler_indices':D.selected,
            'inverse_matrices':matrices,
            'Jacobi_target_dimensions':target_dimensions,
            'residual_equation_counts_by_weight':residual_dimensions,
            'residual_equation_count':sum(residual_dimensions),
            'maximum_positive_weight':7,
            'exact_rational_recursion_evaluation_passed':True,
            'full_formal_model_not_a_truncation':True,
            'irreducible_decomposition_not_claimed':True}


def obstruction_dimension(quadrics,singular):
    x=lambda i:f'x({i})'
    text=lambda row:'+'.join(f'({a})*{x(i)}*{x(j)}' for (i,j),a in sorted(row.items()))
    ideal=','.join(text(row) for row in quadrics)
    source='LIB "elim.lib"; ring r=0,(x(0..23)),dp; ideal I='+ideal+';\n'
    source+='ideal J=I,x(11),x(15),x(20); ideal G0=std(J+ideal(x(19),x(21)));\n'
    source+='print("ZERO="+string(size(G0))+";"+string(dim(G0))+";"+string(mult(G0))+";"+string(hilb(G0,2)));\n'
    source+='list SA=sat(J+ideal(x(21)),ideal(x(19))); ideal GA=std(SA[1]);\n'
    source+='list SB=sat(J+ideal(x(19)),ideal(x(21))); ideal GB=std(SB[1]);\n'
    source+='ideal LA=x(23),x(22),x(21),x(20),x(18),x(15),x(11),x(8),x(7),x(6),x(5)+x(9),x(4)-3*x(12),x(3),x(2),x(1);\n'
    source+='ideal LB=x(23),x(22),x(20),x(19),x(18),x(15),x(13),x(12),x(11),x(6),x(5),x(4),x(3),x(2),x(1)+3*x(7);\n'
    source+='print("A="+string(dim(GA))+";"+string(size(reduce(GA,std(LA))))+";"+string(size(reduce(LA,GA))));\n'
    source+='print("B="+string(dim(GB))+";"+string(size(reduce(GB,std(LB))))+";"+string(size(reduce(LB,GB)))); quit;\n'
    with tempfile.TemporaryDirectory() as directory:
        path=Path(directory)/'check.sing';path.write_text(source)
        result=subprocess.run([singular,'-q',str(path)],capture_output=True,text=True,check=True)
    lines=[line.strip().replace(' ','') for line in result.stdout.splitlines()
           if line.startswith(('ZERO=','A=','B='))]
    assert lines==['ZERO=37;13;29;1,6,13,8,1,0','A=9;0;0','B=9;0;0'],result.stdout+result.stderr
    return {'closed_stratum_dimension':13,'closed_stratum_Groebner_size':37,
            'closed_stratum_Hilbert_series':'(1+6*t+13*t^2+8*t^3+t^4)/(1-t)^13',
            'closed_stratum_degree':29,'nonzero_strata_closure_dimensions':[9,9],
            'normal_quadratic_scheme_dimension':13,
            'full_local_dimension_upper_bound':24}


def radical_point_obstruction(E,coordinates,singular):
    old=V.combine({26:1,29:2,32:3,48:4,103:5,109:1,122:1},E)
    for j,a in zip([1,2,3],[-3,-2,-4]):old=V.exp_action(V.vector(V.POSITIVE_ROOTS[j]),old,a)
    q=V.combine(RADICAL_POINT,E)
    assert not V.restrict(P.badd(old,q,-1))
    assert not V.restrict(P.linearized(q,q))
    D,orbit,normal,selected_lie=local_linear_data(q,E,coordinates)
    assert len(D)==91 and len(orbit)==11 and len(normal)==24
    basis=[V.combine(row,E) for row in normal];rows={}
    for i,j in cwr(range(24),2):
        rem,_=D.solve(V.restrict(P.linearized(basis[i],basis[j])))
        for key,a in rem.items():rows.setdefault(key,{})[i,j]=a*(1 if i==j else 2)
    quadrics=L.reduced_rows(list(rows.values()))
    assert len(quadrics)==37 and sum(map(len,quadrics))==291
    assert all({(i,i):1} in quadrics for i in [11,15,20])
    assert {(19,21):1} in quadrics
    assert set(range(24))-{i for row in quadrics for m in row for i in m}=={0,16,17}
    action=L.Span();action_basis=[];lie=lie_basis()
    for i,j in combinations(range(15),2):
        b=P.wedge(lie[i],lie[j]);rem,c=coordinates.solve(V.restrict(b));assert not rem
        if action.add(c,len(action_basis))[0]:action_basis.append(b)
    action_tangent=len(action)-L.rank([V.restrict(P.linearized(q,b)) for b in action_basis])
    assert len(action)==100 and action_tangent==34
    return {'point_Euler_coordinates':encode(RADICAL_POINT),
            'conjugating_positive_root_indices':[1,2,3],
            'conjugating_parameters':[-3,-2,-4],
            'tangent_dimension':35,'orbit_dimension':11,'normal_dimension':24,
            'normal_basis_Euler_coordinates':[encode(r) for r in normal],
            'orbit_basis_Euler_coordinates':[encode(r) for r in orbit],
            'quadratic_obstructions':[encode(row) for row in quadrics],
            'quadratic_obstruction_count':37,'quadratic_free_indices':[0,16,17],
            'action_bivector_space_dimension':100,'tangent_inside_action_space':34,
            'not_a_full_formal_ideal':True,
            **obstruction_dimension(quadrics,singular)}


def compute(singular):
    data=V.R.restriction_data(1);E=data['Euler'];coordinates=data['Euler_restriction']
    weights=intrinsic_degrees(E)
    return {'version':'v0.16','date':'2026-12-06','arithmetic':'Q',
            'all_intrinsic_directions':126,
            'constant_point_full_local_model':constant_model(E,coordinates,weights),
            'radical_fixed_point_quadratic_bound':radical_point_obstruction(E,coordinates,singular)}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--singular',default=shutil.which('Singular'))
    args=parser.parse_args()
    if not args.singular:parser.error('Singular is required; use --singular /path/to/Singular')
    result=compute(args.singular)
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,separators=(',',':'))+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full 28-variable finite local model; full Ga4-sample local dimension <=24.')
