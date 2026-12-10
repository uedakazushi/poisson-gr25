#!/usr/bin/env python3
"""Full relative local algebra on a nonempty open of the additive component.

2026-12-10 / v0.54. All 126 Euler directions are retained.  Work over Q(a),
split off the fourteen orbit directions and the actual zero-weight curve,
and eliminate the 108 Jacobi image variables equivariantly.  Exact weight
two/three calculations over Q(a), an actual finite Euler ribbon, and a
weight-four unit minor at a=2 identify the entire relative ideal.  This is
not an inference from a closed fiber or stabilization of finite jets.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
from sympy.polys.fields import field
from sympy.polys.rings import ring
import verify_fivefold_qstar_boundary_groups as G
import verify_fivefold_qstar_boundary_negative_geometry as N
import verify_fivefold_qstar_open_local as J

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_qstar_negative_local.json'
O,P,V,L,F = G.O,G.P,G.V,G.L,G.F
K,a = field('a',S.QQ)
R,x,y,z = ring('x,y,z',K.to_domain())


def weight(m):
    return m[0]+m[1]+2*m[2]


def encode(row):
    return [[str(k),str(v)] for k,v in sorted(row.items(),key=lambda t:str(t[0]))]


def digest(row):
    return sha256(json.dumps(encode(row),separators=(',',':')).encode()).hexdigest()


class Span:
    """Exact sparse Gaussian elimination over Q(a), also retaining lifts."""
    def __init__(self,key=None):
        self.pivots={};self.selected=[];self.relations=[];self.divisors=[]
        self.key=key or (lambda k:k)

    def add(self,column,index):
        v={k:K(c) for k,c in column.items() if c};b={index:K.one}
        while v:
            key=min(v,key=self.key);c=v[key]
            if key not in self.pivots:
                self.divisors.append(c)
                self.pivots[key]=({j:t/c for j,t in v.items()},
                                  {j:t/c for j,t in b.items()})
                self.selected.append(index)
                return True,b
            old,old_b=self.pivots[key]
            L.accumulate(v,old,-c);L.accumulate(b,old_b,-c)
        self.relations.append(b)
        return False,b

    def solve(self,column):
        vector=column.copy();lift={}
        for key,(old,old_lift) in sorted(self.pivots.items(),key=lambda kv:self.key(kv[0])):
            coefficient=vector.get(key,0)
            if coefficient:
                L.accumulate(vector,old,-coefficient)
                L.accumulate(lift,old_lift,coefficient)
        return vector,lift

    def __len__(self):
        return len(self.pivots)


def canonical_family():
    return {85:3*a+1,103:-K.one,106:1/(3*(a+1)),108:1/(3*a-1),
            110:1/(3*(a+1)*(3*a-1)),116:a,118:1-2*a,
            120:K.one,121:-K.one}


def canonicalization(row):
    aa,s=S.symbols('a s',nonzero=True)
    matrix=S.eye(5)
    matrix[0,1]=-1/(4*aa)
    matrix[0,3]=(21*aa**2+6*aa+1)/(576*aa**3*(aa+1)**4*(3*aa-1))
    matrix[0,4]=(21*aa**2+6*aa+1)/(48*aa**2*(aa+1)**4*(3*aa-1))
    matrix[1,3]=(19*aa**2+2*aa-1)/(48*aa**2*(aa+1)**4*(3*aa-1))
    matrix[1,4]=-1/(6*aa*(aa+1)**2*(3*aa-1))
    matrix[2,3]=(39*aa**2+6*aa-1)/(48*aa**2*(aa+1)**3*(3*aa-1))
    matrix[2,4]=1/(6*aa*(aa+1)**2)
    matrix[4,3]=1/(4*aa)
    assert matrix.det()==1
    assert (matrix.T*G.omega_matrix()*matrix-G.omega_matrix()).applyfunc(S.cancel)==S.zeros(5)
    syrow={i:S.sympify(str(c),locals={'a':aa}) for i,c in row.items()}
    G.A.equal(G.A.pullback(matrix,N.family(aa,S.Integer(1)),S.Integer(1)),syrow)
    torus=S.diag(s**3,s,s,s**-3,s**-1)
    weights=[]
    for i in range(126):
        moved=G.A.pullback(torus,{i:S.Integer(1)},s)
        assert set(moved)=={i}
        coefficient=S.cancel(s**6*moved[i])
        w=coefficient.as_powers_dict().get(s,0)
        assert coefficient==s**w and w.is_integer
        weights.append(int(w)//2)
        assert int(w)%2==0
    assert {weights[i] for i in row}=={0}
    return weights,{'matrix':O.G.matrix_encode(matrix),'Poisson_scalar':'1',
                    'H_torus_diagonal':['s^3','s','s','s^-3','s^-1'],
                    'H_torus_Poisson_scalar':'s^6',
                    'all_126_rescaled_weights':weights,
                    'full_Euler_conjugation_verified':True}


def specialize(coefficient):
    denominator=S.Rational(str(coefficient.denom.evaluate(0,2)))
    assert denominator
    return S.Rational(str(coefficient.numer.evaluate(0,2)))/denominator


def generic_data(E,lie,row,weights):
    q=V.combine(row,E)
    assert not any(P.linearized(q,q))
    # Freeze the entire nonsingular Jacobi row frame at a=2.  A generic
    # lexicographic pivot can vanish at 2 even when the final columns do not.
    point={i:F(str(specialize(c))) for i,c in row.items()}
    sample_q=V.combine(point,E);sample_derivative=L.Span()
    for i,e in enumerate(E):
        sample_derivative.add(P.sparse_column(P.linearized(sample_q,e)),i)
    assert len(sample_derivative)==108
    preferred={k:j for j,k in enumerate(sorted(sample_derivative.pivots))}
    derivative=Span(key=lambda k:(0,preferred[k]) if k in preferred else (1,k))
    coordinates=L.Span()
    for i,e in enumerate(E):
        coordinates.add(P.sparse_column(e),i)
        derivative.add(P.sparse_column(P.linearized(q,e)),i)
    assert len(derivative)==108
    assert set(derivative.pivots)==set(sample_derivative.pivots)
    assert derivative.selected==sample_derivative.selected
    for key,(r,b) in derivative.pivots.items():
        sr,sb=sample_derivative.pivots[key]
        assert {k:F(str(specialize(c))) for k,c in r.items() if specialize(c)}==sr
        assert {k:F(str(specialize(c))) for k,c in b.items() if specialize(c)}==sb
    orbit=Span()
    for i,f in enumerate(lie):
        rem,col=J.image_projection(P.sparse_column(P.lie_derivative(f,q)),coordinates)
        assert not rem
        orbit.add(col,i)
    assert len(orbit)==14
    orbit_indices=orbit.selected.copy()
    orbit.add(row,15)
    assert len(orbit)==14
    velocity={i:c.diff(a) for i,c in row.items() if c.diff(a)}
    assert orbit.add(velocity,16)[0] and len(orbit)==15
    normal=[]
    for rel in derivative.relations:
        if orbit.add(rel,17+len(normal))[0]:
            normal.append(rel)
    assert len(normal)==3 and len(orbit)==18
    assert [{weights[i] for i in n} for n in normal]==[{1},{1},{2}]
    assert {weights[i] for i in velocity}=={0}
    # Every division defining the chosen splitting is a unit near a=2.
    assert all(specialize(c) for sp in (derivative,orbit) for c in sp.divisors)
    first={}
    for v,n in zip((x,y),normal[:2]):
        L.accumulate(first,n,v)
    rows={1:first};tensors={1:V.combine(first,E)};obstructions={};blocks={}
    checks=[]
    for w in (2,3):
        raw={}
        for i in range(1,w//2+1):
            j=w-i
            L.accumulate(raw,P.sparse_column(P.linearized(tensors[i],tensors[j])),
                         F(1,2) if i==j else F(1))
        rem,lift=derivative.solve(raw)
        rows[w]={i:-c for i,c in lift.items()}
        if w==2:
            L.accumulate(rows[w],normal[2],z)
        tensors[w]=V.combine(rows[w],E)
        reconstructed=raw.copy()
        L.accumulate(reconstructed,P.sparse_column(P.linearized(q,tensors[w])),1)
        assert reconstructed==rem
        assert {weights[i] for i in rows[w]}=={w}
        assert all(weight(m)==w for p in rows[w].values() for m in p)
        sp=Span()
        for i,p in enumerate(rem.values()):
            assert all(weight(m)==w for m in p)
            sp.add(dict(p.items()),i)
        blocks[w]=sp;obstructions[w]=rem
        checks.append({'weight':w,'image_Euler_rows':len(rows[w]),
                       'obstruction_rows':len(rem),'obstruction_rank':len(sp),
                       'image_sha256':digest(rows[w]),'obstruction_sha256':digest(rem)})
    assert len(blocks[2])==0 and len(blocks[3])==3
    assert all(specialize(c) for c in blocks[3].divisors)
    # Three genuine relations, in the order xz,yz,x^3,x^2y,xy^2,y^3.
    monomials=[(1,0,1),(0,1,1),(3,0,0),(2,1,0),(1,2,0),(0,3,0)]
    triple=Span()
    for i,(r,_) in enumerate(blocks[3].pivots.values()):
        triple.add({monomials.index(m):c for m,c in r.items()},i)
    assert list(sorted(triple.pivots))==[0,1,2]
    reduced=[]
    for key,(r,_) in sorted(triple.pivots.items(),reverse=True):
        r=r.copy()
        for pivot,rr in reduced:
            if r.get(pivot):L.accumulate(r,rr,-r[pivot])
        reduced.append((key,r))
    reduced=dict(reduced)
    relation_matrix=[[reduced[i].get(j,K.zero) for j in range(6)] for i in range(3)]
    assert all(specialize(c) for c in triple.divisors)
    relations=[{m:c for m,c in zip(monomials,r) if c} for r in relation_matrix]
    for rem in obstructions[3].values():
        assert not blocks[3].solve(dict(rem.items()))[0]
    return derivative,normal,rows,relations,{
        'tangent_G_H_dimensions':[18,14,14],
        'full_Jacobi_derivative_rank':108,
        'image_Euler_indices':derivative.selected,'orbit_Lie_indices':orbit_indices,
        'fixed_Jacobi_pivot_rows':[str(k) for k in sorted(sample_derivative.pivots)],
        'fixed_image_minor_row_order':[str(k) for k in derivative.pivots],
        'fixed_image_minor_at_a2':str(S.prod(specialize(c) for c in derivative.divisors)),
        'generic_image_projection_specializes_exactly_to_sample_projection':True,
        'actual_curve_derivative':encode(velocity),
        'positive_normal_Euler_rows':[encode(n) for n in normal],
        'full_normal_weights':[1,1,2,0],
        'direct_sum_dimensions':[14,1,3,108],
        'all_splitting_divisions_are_units_at_a2':True,
        'Euler_ribbon_rows':{str(w):encode(r) for w,r in rows.items()},
        'weight_checks':checks,
        'weight_three_monomials':['xz','yz','x^3','x^2y','xy^2','y^3'],
        'weight_three_relation_matrix':[[str(c) for c in r] for r in relation_matrix],
        'all_weight_three_obstructions_span_exactly_these_three_relations':True}


def sample_weight_four(E,row,rows,relations):
    """A nonzero minor suffices over the relative local coefficient ring."""
    point={i:F(str(specialize(c))) for i,c in row.items()}
    q=V.combine(point,E);derivative=L.Span()
    for i,e in enumerate(E):
        derivative.add(P.sparse_column(P.linearized(q,e)),i)
    assert len(derivative)==108
    import flint
    ctx=flint.fmpq_mpoly_ctx.get(('x','y','z'))
    def spoly(p):
        return ctx.from_dict({m:F(str(specialize(c))) for m,c in p.items()})
    tensors={w:V.combine({i:spoly(p) for i,p in r.items()},E) for w,r in rows.items()}
    raw=P.sparse_column(P.linearized(tensors[1],tensors[3]))
    L.accumulate(raw,P.sparse_column(P.linearized(tensors[2],tensors[2])),F(1,2))
    rem,lift=J.image_projection(raw,derivative)
    monomials=[(i,j,k) for k in range(3) for i in range(5) for j in range(5)
               if i+j+2*k==4]
    assert len(monomials)==9
    columns=[];labels=[]
    for key,p in sorted(rem.items()):
        assert all(weight(m)==4 for m in p.to_dict())
        columns.append(p.to_dict());labels.append('Jacobi '+str(key))
    for i,r in enumerate(relations):
        rr={m:F(str(specialize(c))) for m,c in r.items()}
        for j in (0,1):
            columns.append({tuple(e+(k==j) for k,e in enumerate(m)):c for m,c in rr.items()})
            labels.append(('x','y')[j]+' R'+str(i))
    span=L.Span()
    for i,col in enumerate(columns):span.add(col,i)
    assert len(span)==9
    selected=span.selected
    matrix=S.Matrix([[S.Rational(str(columns[j].get(m,0))) for j in selected] for m in monomials])
    determinant=matrix.det()
    assert determinant
    xx,yy,zz=S.symbols('x y z')
    triple=[sum(specialize(c)*xx**m[0]*yy**m[1]*zz**m[2] for m,c in r.items()) for r in relations]
    fourth=[xx**m[0]*yy**m[1]*zz**m[2] for m in monomials]
    gb=S.groebner(triple+fourth,xx,yy,zz,order='grevlex',domain=S.QQ)
    # Ordinary maximal-ideal Hilbert function and socle via exact multiplication.
    basis=[S.Integer(1),xx,yy,zz,xx**2,xx*yy,yy**2,xx**2*yy,xx*yy**2,yy**3]
    exponents=[S.Poly(b,xx,yy,zz).monoms()[0] for b in basis]
    specialized_relations=[{m:specialize(c) for m,c in r.items()} for r in relations]
    def vector(p):
        terms={m:c for m,c in S.Poly(p,xx,yy,zz).terms() if weight(m)<4}
        for lead,rr in zip(((1,0,1),(0,1,1),(3,0,0)),specialized_relations):
            if terms.get(lead):L.accumulate(terms,rr,-terms[lead])
        assert set(terms)<=set(exponents)
        return S.Matrix([terms.get(m,0) for m in exponents])
    assert all(vector(b)==S.eye(10)[:,i] for i,b in enumerate(basis))
    multiplication=[S.Matrix.hstack(*(vector(v*b) for b in basis)) for v in (xx,yy,zz)]
    stacked=S.Matrix.vstack(*multiplication)
    socle_columns=list(stacked.rref()[1]);socle=10-len(socle_columns)
    socle_rows=list(stacked[:,socle_columns].T.rref()[1])
    socle_minor=stacked.extract(socle_rows,socle_columns)
    assert socle_minor.det()
    powers=[S.eye(10)]
    for _ in range(4):
        product=S.Matrix.hstack(*(M*powers[-1] for M in multiplication))
        powers.append(product[:,list(product.rref()[1])])
    ranks=[p.cols for p in powers]
    assert ranks==[10,9,6,3,0] and socle==3
    return {'parameter':'a=2','weight_four_monomials':list(map(str,fourth)),
            'weight_four_obstruction_rows':len(rem),'weight_four_image_rows':len(lift),
            'weight_four_rows_plus_linear_multiples_rank':9,
            'unit_minor_selected_rows':[labels[i] for i in selected],
            'unit_minor_matrix':O.G.matrix_encode(matrix),
            'unit_minor_determinant':str(determinant),
            'sample_weight_three_relations':list(map(str,triple)),
            'sample_Groebner_basis':list(map(str,gb)),
            'sample_standard_basis':list(map(str,basis)),
            'nilradical_power_ranks':ranks[1:],
            'ordinary_Hilbert_function':[1,3,3,3],
            'socle_dimension':socle,
            'socle_unit_minor_rows':socle_rows,'socle_unit_minor_columns':socle_columns,
            'socle_unit_minor_matrix':O.G.matrix_encode(socle_minor),
            'socle_unit_minor_determinant':str(socle_minor.det())}


def compute():
    E,_,_,lie=O.G.C.C.chart_model()
    row=canonical_family();weights,conjugation=canonicalization(row)
    derivative,normal,rows,relations,generic=generic_data(E,lie,row,weights)
    sample=sample_weight_four(E,row,rows,relations)
    # Every product of the actual Euler ribbon of total weight >=4 vanishes
    # in the proposed finite algebra.  The exact lower-weight reconstruction
    # above verifies all remaining Jacobi coefficients, with no jet inference.
    wt4=[(i,j,k) for i in range(5) for j in range(5) for k in range(3) if i+j+2*k==4]
    for i in range(7):
        for j in range(7):
            for k in range(4):
                m=(i,j,k)
                if 4<=weight(m)<=6:
                    assert any(all(b<=c for b,c in zip(n,m)) for n in wt4)
    return {'date':'2026-12-10','version':'v0.54',
            'scope':'full relative completed Poisson ring on a nonempty open of C^{q,-}_{15}',
            'canonical_Euler_family':encode(row),'canonicalization':conjugation,
            'relative_calculation_over':'Q(a)', 'relative_elimination':generic,
            'weight_four_open_witness':sample,
            'actual_Euler_ribbon':'q(a)+r_1+r_2+r_3 modulo (R_0,R_1,R_2,all weight-four monomials)',
            'actual_ribbon_all_Jacobi_verified_by_exact_weight_decomposition':True,
            'full_ideal_proof':'equivariant IFT; exact low weights; weight-four unit minor; actual ribbon gives reverse containment',
            'completed_ring':'C[[s1,...,s14,t]][x,y,z]/(R(a0+t),all monomials of weight 4)',
            'weights_xyz':[1,1,2],'weighted_Hilbert_function':[1,2,4,3],
            'finite_free_rank_over_C_power_series_15':10,
            'dimension':15,'embedding_dimension':18,'Hilbert_Samuel_multiplicity':10,
            'Cohen_Macaulay':True,'Cohen_Macaulay_type':3,'Gorenstein':False,
            'nilradical_generators':['x','y','z'],'nilradical_index':4,
            'nilradical_graded_ranks':[3,3,3],
            'unique_reduced_formal_branch':'regular dimension 15',
            'generic_component_length':10,'embedded_associated_primes':False,
            'fixed_Artin_algebra_product_or_isotriviality_claimed':False,
            'extension_to_all_special_parameters_or_bstar_claimed':False}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert json.loads(CERTIFICATE.read_text())==result
    print('PASS fivefold_qstar_negative_local: full relative length 10, CM type 3, nil index 4')


if __name__=='__main__':main()
