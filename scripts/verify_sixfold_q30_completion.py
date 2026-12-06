#!/usr/bin/env python3
"""Full q30 Kuranishi jets using exact FLINT chart polynomials.

All eight normal and all 222 image directions are retained.  The C-backed
polynomial engine replaces repeated dictionary polynomial multiplications;
it is checked against the existing Schouten implementation on the full
linearized operator and all quadratic normal pairs.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
from time import monotonic
import json
import sympy as S

from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx
import polyvectors as P
import verify_mixed_pj_seventh_local as L
import verify_mixed_pj_seventh_probe as Q

ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates'/'sixfold_q30_completion.json'
CTX=fmpq_mpoly_ctx.get(['a','b','c','d','e','f'])
ZERO=CTX.constant(0)
PAIR_INDEX={pair:i for i,pair in enumerate(P.pairs)}


def as_rational(c):
    return fmpq(c.numerator,c.denominator) if isinstance(c,Fraction) else fmpq(c)


class Bivector:
    def __init__(self,entries):
        self.entries=entries
        self.matrix=[[ZERO for _ in range(6)] for _ in range(6)]
        for (i,j),p in zip(P.pairs,entries):
            self.matrix[i][j]=p
            self.matrix[j][i]=-p
        self.derivatives=[[p.derivative(l) for l in range(6)] for p in entries]

    @classmethod
    def from_chart(cls,vector):
        return cls([CTX.from_dict({m:as_rational(c) for m,c in p.items()}) for p in vector])

    def column(self):
        return {(i,m):c for i,p in enumerate(self.entries) for m,c in p.to_dict().items()}

    def bracket(self,other):
        column={}
        for component,(i,j,k) in enumerate(P.triples):
            value=ZERO
            for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
                sign=1 if b<c else -1
                pair=PAIR_INDEX[min(b,c),max(b,c)]
                da=self.derivatives[pair]
                db=other.derivatives[pair]
                for l in range(6):
                    if self.matrix[a][l] and db[l]:
                        value += sign*self.matrix[a][l]*db[l]
                    if other.matrix[a][l] and da[l]:
                        value += sign*other.matrix[a][l]*da[l]
            column.update({(component,m):c for m,c in value.to_dict().items()})
        return column


def combine(basis,row):
    result=[ZERO for _ in P.pairs]
    for i,c in row.items():
        if c:
            result=[p+as_rational(c)*q for p,q in zip(result,basis[i].entries)]
    return Bivector(result)


def row_basis(rows):
    """Exact filtered row reduction in FLINT, retaining every higher term."""
    rows=list(rows)
    monomials=sorted(set().union(*(set(row) for row in rows)),
                     key=lambda m:(len(m),m))
    matrix=fmpq_mat([[row.get(m,0) for m in monomials] for row in rows])
    reduced,rank=matrix.rref()
    return [{m:reduced[i,j] for j,m in enumerate(monomials) if reduced[i,j]}
            for i in range(rank)]


def full_ideal_basis(rows,order):
    constant=row_basis(rows.values())
    print('q30 constant row rank',len(constant),flush=True)
    multiples=[]
    for row in constant:
        first=min(map(len,row))
        for degree in range(order-first+1):
            for multiplier in combinations_with_replacement(range(8),degree):
                multiples.append({tuple(sorted(m+multiplier)):c for m,c in row.items()
                                  if len(m)+degree<=order})
    return constant,row_basis(multiples)


QUINTICS=[(3,3,3,7,7),(3,3,4,7,7),(3,4,4,7,7),(4,4,4,7,7),
          (3,4,4,6,7),(4,4,4,6,7)]


def summarize(rows,normal_rows,records):
    """All five-jets, six new monomial generators, and the unchanged radical."""
    expected=json.loads((ROOT/'certificates/sixfold_intrinsic_step.json').read_text())
    assert json.loads(json.dumps(normal_rows))==expected['normal_B']
    constant,full=full_ideal_basis(rows,5)
    counts=Counter(min(map(len,row)) for row in full)
    assert counts=={2:2,3:24,4:116,5:388}
    assert len(constant)==277 and len(full)==530 and len(rows)==2853
    initials=[L.primitive({m:c for m,c in row.items() if len(m)==min(map(len,row))})
              for row in full]
    assert all(any(i>=5 for i in m) for row in initials for m in row)
    four=row_basis([{m:c for m,c in row.items() if len(m)<=4} for row in rows.values()])
    assert Counter(min(map(len,row)) for row in four)=={2:2,3:18,4:77}
    x=S.symbols('x0:8')
    def expression(row):
        return sum(S.Rational(str(c))*S.prod(x[i] for i in m) for m,c in row.items())
    initial4=[L.primitive({m:c for m,c in row.items() if len(m)==min(map(len,row))})
              for row in four]
    old=S.groebner([expression(row) for row in initial4],*x,order='grevlex',domain=S.QQ)
    assert len(old.polys)==18
    for i,power in ((5,6),(6,3),(7,3)):
        assert old.reduce(x[i]**power)[1]==0
    extra=[S.prod(x[i] for i in m) for m in QUINTICS]
    assert all(old.reduce(f)[1]==f for f in extra)
    quotient=L.Span()
    selected=[]
    remainder_matrix=[]
    for index,row in enumerate(initials):
        if min(map(len,row))!=5:continue
        remainder=old.reduce(expression(row))[1]
        if not remainder:continue
        column={tuple(i for i,k in enumerate(m) for _ in range(k)):fmpq(str(c))
                for m,c in S.Poly(remainder,*x).terms()}
        assert set(column)<=set(QUINTICS)
        if quotient.add(column,index)[0]:
            selected.append(index)
            primitive=L.primitive(column)
            remainder_matrix.append([str(primitive.get(m,0)) for m in QUINTICS])
        if len(quotient)==6:break
    assert len(quotient)==6
    current=S.groebner([p.as_expr() for p in old.polys]+extra,*x,
                       order='grevlex',domain=S.QQ)
    def hilbert(gb,degree):
        leading=[tuple(f.LM(order=gb.order).exponents) for f in gb.polys]
        answer=0
        for monomial in combinations_with_replacement(range(8),degree):
            exponent=tuple(monomial.count(i) for i in range(8))
            answer+=not any(all(a<=b for a,b in zip(lm,exponent)) for lm in leading)
        return answer
    assert hilbert(old,5)==410
    assert hilbert(current,5)==404
    model_sixth=hilbert(current,6)
    normal=[1,8]+[comb(7+d,d)-counts[d] for d in range(2,6)]
    full_hilbert=[sum(normal[j]*comb(21+d-j,d-j) for j in range(d+1))
                  for d in range(6)]
    encoded=[Q.encode_parameter_polynomial(row) for row in initials]
    return {'date':'2026-12-06','version':'v0.17','field':'Q',
            'base_definition':'source_point + seventh_probe.ADDITIONS',
            'normal_basis_dependency':'certificates/sixfold_intrinsic_step.json: normal_B',
            'full_Jacobi_image_dimension':222,'H_orbit_dimension':22,
            'normal_dimension':8,'raw_projected_row_count':len(rows),'maximum_order':5,
            'constant_row_rank':len(constant),'full_truncated_ideal_rank':len(full),
            'initial_dimensions':{str(d):counts[d] for d in range(2,6)},
            'normal_Hilbert_function_through_five':normal,
            'full_Hilbert_function_through_five':full_hilbert,
            'old_initial_ideal_fifth_Hilbert_value':410,
            'new_quintic_monomials':[list(m) for m in QUINTICS],
            'independent_quotient_row_indices':selected,
            'quotient_matrix_in_quintic_order':remainder_matrix,
            'initial_rows_sha256':sha256(json.dumps(encoded,sort_keys=True,
                                     separators=(',',':')).encode()).hexdigest(),
            'K5_equals_K4_plus_six_monomials':True,
            'K5_Groebner_basis_size':len(current.polys),
            'K5_predicted_sixth_Hilbert_value':model_sixth,
            'initial_ideal_radical_coordinate_indices':[5,6,7],
            'power_witnesses':{'x5':6,'x6':3,'x7':3},
            'all_normal_directions_retained':True,
            'all_Jacobi_coefficients_retained':True,
            'all_polynomial_multiples_included_through_five':True,
            'known_full_local_dimension_bounds':[26,27],
            'dimension_determined':False,'all_local_components_classified':False}


class ImageProjector:
    """Use a native exact inverse and the sparse original image columns.

The old pivot-column recursion fills many chart rows.  Solving the fixed
222 square submatrix in C and subtracting the original sparse columns
gives exactly the same projection with far fewer Python operations.
"""
    def __init__(self,image,columns):
        self.selected=image.selected
        self.rows=sorted(image.pivots)
        self.columns=[columns[i] for i in self.selected]
        self.inverse=fmpq_mat([[c.get(r,0) for c in self.columns]
                               for r in self.rows]).inv()

    def solve(self,column):
        coordinates=self.inverse*fmpq_mat([[column.get(r,0)] for r in self.rows])
        residual=column.copy()
        lift={}
        for j,(i,c) in enumerate(zip(self.selected,self.columns)):
            coefficient=coordinates[j,0]
            if coefficient:
                lift[i]=coefficient
                L.accumulate(residual,c,-coefficient)
        return residual,lift


def setup():
    q=P.badd(L.source_point(),L.J.from_B(Q.ADDITIONS))
    base=Bivector.from_chart(q)
    basis=[Bivector.from_chart(b) for b in P.B]
    assert not base.bracket(base)
    image=L.Span()
    image_columns=[]
    for i,(b,old) in enumerate(zip(basis,P.B)):
        column=base.bracket(b)
        assert column==P.sparse_column(P.linearized(q,old))
        image_columns.append(column)
        image.add(column,i)
    assert len(image)==222
    orbit=[P.lie_derivative(v,q) for v in P.vectors]+[q]
    tangent=L.Span()
    for i,v in enumerate(orbit):tangent.add(P.sparse_column(v),i)
    assert len(tangent)==22
    order=sorted(image.relations,key=lambda r:(len(r),sum(abs(int(c.numerator)).bit_length()
                                                            for c in r.values())))
    normals=[]
    normal_rows=[]
    for relation in order:
        row=L.primitive(relation)
        v=combine(basis,row)
        if tangent.add(v.column(),25+len(normals))[0]:
            normals.append(v)
            normal_rows.append(row)
    assert len(normals)==8 and len(tangent)==30
    expected=json.loads((ROOT/'certificates/sixfold_intrinsic_step.json').read_text())
    assert json.loads(json.dumps(normal_rows))==expected['normal_B']
    projector=ImageProjector(image,image_columns)
    for i,j in combinations_with_replacement(range(8),2):
        column=normals[i].bracket(normals[j])
        assert column==P.sparse_column(P.linearized(
            L.J.from_B(normal_rows[i]),L.J.from_B(normal_rows[j])))
        assert projector.solve(column)==image.solve(column)
    assert L.rank([P.sparse_column(v) for v in orbit]+[n.column() for n in normals]
                  +[basis[i].column() for i in image.selected])==252
    return base,basis,projector,normals,normal_rows


def jets(order=5,checkpoint=None):
    started=monotonic()
    base,basis,image,normals,normal_rows=setup()
    print('q30 full setup',round(monotonic()-started,2),flush=True)
    terms={(i,):v for i,v in enumerate(normals)}
    rows={}
    records=[]
    for degree in range(2,order+1):
        old=sorted(terms.items(),key=lambda item:(len(item[0]),item[0]))
        rhs={}
        for i,(monomial,a) in enumerate(old):
            for other,b in old[i:]:
                if len(monomial)+len(other)!=degree:continue
                L.accumulate(rhs.setdefault(tuple(sorted(monomial+other)),{}),
                             a.bracket(b),fmpq(1,2) if monomial==other else fmpq(1))
        print('q30 brackets',degree,'seconds',round(monotonic()-started,2),flush=True)
        corrections=0
        for monomial,column in rhs.items():
            residual,lift=image.solve(column)
            for row,c in residual.items():rows.setdefault(row,{})[monomial]=c
            if lift:
                if degree<order:
                    terms[monomial]=combine(basis,{i:-c for i,c in lift.items()})
                corrections+=1
        print('q30 projected',degree,'seconds',round(monotonic()-started,2),flush=True)
        if checkpoint:
            import pickle
            with open(checkpoint,'wb') as stream:
                pickle.dump((rows,normal_rows,records),stream)
        constant=row_basis(rows.values())
        record={'degree':degree,'corrections':corrections,
                'constant_initial_counts':dict(Counter(min(map(len,row)) for row in constant)),
                'raw_row_count':len(rows)}
        records.append(record)
        print('q30 stage',record,'seconds',round(monotonic()-started,2),flush=True)
        if checkpoint:
            import pickle
            with open(checkpoint,'wb') as stream:
                pickle.dump((rows,normal_rows,records),stream)
    return rows,normal_rows,records


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,choices=[5],default=5)
    parser.add_argument('--checkpoint',type=Path)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    rows,normals,records=jets(args.order,args.checkpoint)
    assert args.order==5,'The certified characteristic-zero result has order five.'
    result=summarize(rows,normals,records)
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: full q30 five-jet; Hilbert (1,8,34,96,214,404); '
          'six new quintic monomials, radical still (x5,x6,x7)',flush=True)
