#!/usr/bin/env python3
"""Entire E resonance germs at theta=+/-1, over Q(sqrt(3)).

All 126 Jacobi directions, actual polynomial curves/surfaces, exact shared
axes, and full quadratic cokernels are verified. Simultaneous straightening
and Nakayama give the whole rings; finite-jet extrapolation is not used.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from itertools import combinations_with_replacement
import json
import flint
import sympy as S
import verify_fivefold_ef_global as G
import verify_fivefold_f_minus_component as FM
ROOT=Path(__file__).resolve().parents[1]
CERTIFICATE=ROOT/'certificates/fivefold_e_resonance.json'
P,V,L,F=G.P,G.V,G.L,flint.fmpq

class K:
    __slots__=('a','b')
    def __init__(self,a=0,b=0):
        if isinstance(a,K):self.a,self.b=a.a,a.b;return
        self.a=F(str(a));self.b=F(str(b))
    def __add__(self,o):
        o=K(o);return K(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return K(-self.a,-self.b)
    def __sub__(self,o):return self+-K(o)
    def __rsub__(self,o):return K(o)+-self
    def __mul__(self,o):
        o=K(o);return K(self.a*o.a+3*self.b*o.b,self.a*o.b+self.b*o.a)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=K(o);n=o.a*o.a-3*o.b*o.b
        assert n
        return K((self.a*o.a-3*self.b*o.b)/n,(self.b*o.a-self.a*o.b)/n)
    def __rtruediv__(self,o):return K(o)/self
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,o):
        try:o=K(o)
        except (TypeError,ValueError):return False
        return self.a==o.a and self.b==o.b
    def __repr__(self):return str(self.expr())
    def expr(self):return S.Rational(str(self.a))+S.Rational(str(self.b))*S.sqrt(3)

class Span:
    def __init__(self):self.pivots,self.selected,self.relations={ },[],[]
    def add(self,column,index):
        vector={r:K(c) for r,c in column.items() if c};lift={index:K(1)}
        while vector:
            row=min(vector);a=vector[row]
            if row not in self.pivots:
                self.pivots[row]=({r:c/a for r,c in vector.items()},{i:c/a for i,c in lift.items()})
                self.selected.append(index);return True,lift
            old,oldlift=self.pivots[row]
            L.accumulate(vector,old,-a);L.accumulate(lift,oldlift,-a)
        self.relations.append(lift);return False,lift
    def solve(self,column):
        vector={r:K(c) for r,c in column.items() if c};lift={}
        for row,(old,oldlift) in sorted(self.pivots.items()):
            a=vector.get(row,0)
            if a:L.accumulate(vector,old,-a);L.accumulate(lift,oldlift,a)
        return vector,lift
    def __len__(self):return len(self.pivots)

def span(columns):
    z=Span()
    for i,col in enumerate(columns):z.add(col,i)
    return z

def encode(row):return [[i,str(K(c).a),str(K(c).b)] for i,c in sorted(row.items()) if c]
def decode(row):return {i:K(a,b) for i,a,b in row}
def field_row(row):return {i:K(c) for i,c in row.items() if c}
def family(u,v):
    row={}
    for key,co in [('theta',K(1)),('constant',K(u)),('linear',K(v))]:
        for i,c in G.DATA['E'][key].items():row[i]=row.get(i,K(0))+co*K(c)
    return {i:c for i,c in row.items() if c}


SURFACE=[[[[34, '-8', '4'], [35, '0', '16/3'], [50, '0', '3'], [51, '-6', '4'], [53, '6', '0'], [54, '-8', '0'], [64, '-8', '0'], [69, '48', '0'], [83, '-12', '0'], [89, '48', '0'], [94, '6', '0'], [97, '16', '0'], [101, '6', '0'], [102, '8', '0'], [107, '-48', '0'], [116, '36', '0'], [118, '-36', '0'], [121, '36', '0']], [[29, '-1/2', '-1/2'], [32, '-2/3', '-1/2'], [34, '4', '3'], [48, '-1/2', '-3/8'], [50, '-3', '-7/4'], [51, '-1', '0'], [53, '-7', '-4'], [64, '8', '16/3'], [67, '28/3', '16/3'], [83, '7', '4'], [94, '1', '0']], [[29, '115/144', '4/9'], [32, '8/9', '37/72'], [48, '2/3', '37/96']]], [[[5, '1/2', '1/18'], [14, '1/16', '-1/12'], [17, '-1/12', '-3/8'], [19, '0', '3/4'], [20, '1/2', '0'], [25, '5/12', '-1/6'], [26, '7/96', '-1/24'], [27, '5/16', '1/8'], [28, '5/12', '-1/8'], [30, '1/6', '5/12'], [31, '0', '2/9'], [33, '1', '0'], [39, '0', '1/32'], [42, '1/16', '1/8'], [44, '-3/8', '0'], [45, '0', '3/4'], [46, '0', '1/8'], [47, '1/8', '-1/12'], [49, '-3/4', '0'], [52, '0', '-3/2'], [60, '1', '0'], [61, '-1/12', '-1/8'], [62, '0', '-3/4'], [63, '3/2', '0'], [66, '0', '4'], [74, '3/4', '0'], [77, '0', '3/2'], [81, '-3/4', '0'], [91, '1/16', '-1/8'], [92, '-9/8', '0'], [93, '0', '-3/4'], [96, '1', '0']], [[5, '-35/144', '-5/36'], [14, '11/192', '1/48'], [17, '1/4', '7/48'], [25, '-1/24', '-5/96'], [26, '-1/96', '-1/96'], [27, '-1/4', '-1/8'], [28, '0', '-1/48'], [30, '-1/3', '-5/24'], [39, '-1/32', '-7/384'], [42, '-7/96', '-1/24'], [46, '-1/8', '-7/96'], [47, '1/48', '0'], [61, '1/6', '1/9'], [91, '1/48', '0']], [[26, '115/6912', '1/108']]], [[[1, '-1/192', '0'], [2, '1/96', '-1/432'], [3, '-1/48', '0'], [4, '0', '-1/24'], [10, '0', '-1/64'], [11, '0', '-1/576'], [12, '-1/64', '0'], [16, '1/24', '0'], [21, '1/256', '0'], [22, '1/96', '1/576'], [24, '1/48', '0'], [36, '0', '-1/768'], [38, '-1/64', '0'], [40, '-1/32', '0'], [41, '0', '-1/32'], [56, '0', '-1/64']], [[1, '1/1152', '11/13824'], [2, '-7/1728', '-1/432'], [11, '1/512', '1/1152'], [21, '-23/9216', '-1/768'], [22, '-1/288', '-1/384'], [36, '1/768', '7/9216']]], [[[0, '-1/2304', '0'], [6, '-1/3072', '0']]]]

def rank_witness(columns):
    ss=span(columns);keys=sorted(ss.pivots);ids=list(ss.selected);n=len(ids)
    matrix=[]
    for key in keys:
        aa=[K(columns[i].get(key,0)) for i in ids]
        matrix.append([v.a for v in aa]+[3*v.b for v in aa])
    for key in keys:
        aa=[K(columns[i].get(key,0)) for i in ids]
        matrix.append([v.b for v in aa]+[v.a for v in aa])
    determinant=flint.fmpq_mat(matrix).det();assert determinant
    return ss,{'rank':n,'selected_columns':ids,'selected_rows':[str(k) for k in keys],
               'restriction_of_scalars_minor_determinant':str(determinant),
               'all_column_relations':list(map(encode,ss.relations))}

def addrows(a,b,c=K(1)):
    r=dict(a);L.accumulate(r,b,c);return r

def evaluate(rows,w,z):
    result={}
    for j,rr in enumerate(rows):
        for i,r in enumerate(rr):L.accumulate(result,r,K(w**i*z**j))
    return result

def full_polynomial_jacobi(rows,E):
    tensors=[[V.combine(r,E) for r in rr] for rr in rows]
    total={}
    for j,rr in enumerate(tensors):
        for i,x in enumerate(rr):
            for l,ss in enumerate(tensors):
                for k,y in enumerate(ss):
                    L.accumulate(total.setdefault((i+k,j+l),{}),
                                 P.sparse_column(P.linearized(x,y)),K('1/2'))
    assert not any(total.values())
    return {'all_parameter_coefficient_rows_zero':True,
            'parameter_monomials_checked':[list(k) for k in sorted(total)]}

def local_data(u,E,degrees,lie,ec):
    row=family(u,K(-24,4));q=V.combine(row,E)
    D,dcert=rank_witness([P.sparse_column(P.linearized(q,e)) for e in E])
    orbit=[ec(P.lie_derivative(f,q)) for f in lie]+[row]
    H,hcert=rank_witness(orbit);normals=[]
    candidates=[field_row(G.DATA['E'][key]) for key in ('linear','constant')]+D.relations
    for r in candidates:
        if H.add(r,16+len(normals))[0]:normals.append(r)
    full,fullcert=rank_witness(orbit+normals+[{i:K(1)} for i in D.selected])
    assert len(full)==126
    nn=[V.combine(r,E) for r in normals];residual={};lifts={}
    for i,j in combinations_with_replacement(range(len(normals)),2):
        col=P.sparse_column(P.linearized(nn[i],nn[j]))
        if i==j:col={k:c/2 for k,c in col.items()}
        rem,lift=D.solve(col);lifts[f'{i},{j}']=encode(lift)
        for key,c in rem.items():residual.setdefault(key,{})[(i,j)]=c
    obstructions=span(list(residual.values()))
    expected=([{(0,1):K(1),(1,1):K(1)}] if u else
              [{(0,2):K(1)},{(0,3):K(1)},{(1,3):K(1)}])
    assert len(obstructions)==len(expected)
    assert all(not obstructions.solve(r)[0] for r in expected)
    assert (126-len(D),hcert['rank'],len(normals))==((16,14,2) if u else (17,13,4))
    return row,orbit,normals,D,full,{
        'base_Euler':encode(row),'full_Jacobi':dcert,'full_H_orbit':hcert,
        'normal_Euler':list(map(encode,normals)),
        'normal_coefficient_degrees':[sorted({degrees[i] for i in r}) for r in normals],
        'full_orbit_normal_image_basis':fullcert,
        'quadratic_obstruction_basis':[[[list(m),str(c)] for m,c in r.items()] for r,_ in obstructions.pivots.values()],
        'all_quadratic_image_lifts':lifts}

def conjugacy(qrows,degrees):
    w=S.Symbol('w');rt=S.sqrt(3);red=lambda c:S.cancel(c,extension=rt)
    delta=(w-7-4*rt)*(w+S.Rational(1,2)+rt/4)
    tau=-(12+7*rt)*(w+1)/delta
    rho=rt*w*(w+1)/(36*delta)
    scalar=(w+1)**2/(576*w)
    b=-(w-1)*delta/(2*w*(w+1)**2)
    g=S.Matrix([[-7,6,0,0,0],[-8,7,0,0,0],
                [S.Rational(1,6),-S.Rational(1,6),rho,0,0],
                [0,0,0,-7,-8],[0,0,0,6,7]])
    omega=S.zeros(5);omega[0,3]=omega[1,4]=1;omega[3,0]=omega[4,1]=-1
    assert g.T*omega*g==omega and red(g.det()-rho)==0
    eta=(1-w)/(1+w);TE=S.Matrix([[3,1],[4,1]]);TC=S.Matrix([[1,1],[1,eta**2]])
    B=(TC*S.diag(2*rt*eta,1)*TE.inv()).applyfunc(red)
    inv=(TE*S.diag(1/(2*rt*eta),1)*TC.inv()).applyfunc(red)
    C=S.zeros(5);C[:2,:2],C[2,2],C[3:5,3:5]=B,1,inv.T
    assert (C.T*omega*C-omega).applyfunc(red)==S.zeros(5) and red(C.det()-1)==0
    source={}
    for n,row in enumerate(qrows):
        for i,c in row.items():source[i]=source.get(i,0)+c.expr()*tau**n
    for i,c in G.DATA['E']['constant'].items():source[i]=S.Rational(str(c))
    target={i:red(c) for i,c in G.A.pullback(C,FM.curve(w),S.Integer(1)).items()}
    transformed={i:red(scalar*c) for i,c in G.A.pullback(g,source,rho).items()}
    adjusted={i:red(c*(b if degrees[i]==0 else 1)) for i,c in target.items()}
    assert all(red(transformed.get(i,0)-adjusted.get(i,0))==0 for i in set(transformed)|set(adjusted))
    grading=S.diag(1,1,1,-1,-1)
    assert g*grading==grading*g and C*grading==grading*C
    assert red(S.diff(tau,w))!=0 and b!=0
    return {'parameter':str(tau),'determinant_character':str(rho),'scalar':str(scalar),
        'constant_multiplier':str(b),'E_normalizer_matrix':G.matrix_encode(g),
        'Eprime_pencil_change':G.matrix_encode(C),'all_126_identity_verified':True,
        'both_matrices_preserve_coefficient_degree':True,
        'linear_part_identity_places_common_curve_in_V':True,
        'parameter_nonconstant':True,'branch_components':['E','Eprime','V']}

def compute():
    E,degrees,_,lie=G.C.C.chart_model()
    coordinates=span([P.sparse_column(e) for e in E])
    def ec(tensor):
        rem,r=coordinates.solve(P.sparse_column(tensor));assert not rem;return r
    rows=[[decode(r) for r in rr] for rr in SURFACE]
    assert [len(rr) for rr in rows]==[3,3,2,1]
    assert all(all(degrees[i]==j+1 for i in r) for j,rr in enumerate(rows) for r in rr)
    base,orbit,normals,D,full,zdata=local_data(0,E,degrees,lie,ec)
    assert rows[0][0]==base and rows[1][0]==normals[3]
    rem,projected=full.solve(rows[0][1]);assert not rem
    # Full labels are original 16 orbit columns, followed by four normals.
    ncoords=[projected.get(16+j,K(0)) for j in range(4)]
    assert ncoords==[K(0),K(0),K(8,4),K(0)]
    zdata['common_curve_derivative_normal_projection']=[str(c) for c in ncoords]
    zdata['third_surface_full_polynomial_identity']=full_polynomial_jacobi(rows,E)
    constant=field_row(G.DATA['E']['constant']);linear=field_row(G.DATA['E']['linear'])
    assert not any(P.linearized(V.combine(constant,E),V.combine(constant,E)))
    for r in rows[0]:assert not any(P.linearized(V.combine(constant,E),V.combine(r,E)))
    assert not any(P.linearized(V.combine(base,E),V.combine(linear,E)))
    assert not any(P.linearized(V.combine(linear,E),V.combine(linear,E)))
    one,or1,nn1,D1,full1,odata=local_data(1,E,degrees,lie,ec)
    assert addrows(base,constant)==one
    assert rows[0][1]==addrows(nn1[1],nn1[0],K(-1))
    print('verified both entire tangent/cokernel models and all actual surfaces',flush=True)
    samples={}
    for name,row,tangent in [
        ('second',addrows(evaluate(rows[:1],1,0),constant),
                   addrows(rows[0][1],rows[0][2],K(2))),
        ('third',evaluate(rows,0,1),None)]:
        tensor=V.combine(row,E)
        sd,sdc=rank_witness([P.sparse_column(P.linearized(tensor,e)) for e in E])
        orbitcols=[ec(P.lie_derivative(f,tensor)) for f in lie]
        sg,sgc=rank_witness(orbitcols);sh,shc=rank_witness(orbitcols+[row])
        assert (126-len(sd),len(sg),len(sh))==((15,13,14) if name=='second' else (15,14,15))
        if tangent:assert sh.add(tangent,16)[0] and len(sh)==15
        samples[name]={'Euler':encode(row),'Jacobi':sdc,'G':sgc,'H':shc,
                       'H_family_dimension':15,'full_regular_dimension':15}
    transport=conjugacy(rows[0],degrees)
    print('verified global Eprime/V identifications through all Euler coefficients',flush=True)
    reflection=S.Matrix([[-7,6,0,0,0],[-8,7,0,0,0],[0,0,1,0,0],
                         [0,0,0,-7,-8],[0,0,0,6,7]])
    for u in [0,1]:
        out=G.A.pullback(reflection,G.family('E',u,-24+4*S.sqrt(3)),S.Integer(1))
        expected=G.family('E',u,-24-4*S.sqrt(3))
        assert all(S.cancel(out.get(i,0)-expected.get(i,0),extension=S.sqrt(3))==0 for i in set(out)|set(expected))
    x=S.symbols('x0:4');ideal=[x[0]*x[2],x[0]*x[3],x[1]*x[3]]
    from verify_fivefold_f_positive_resonance import intersection
    primes=[[x[2],x[3]],[x[0],x[3]],[x[0],x[1]]]
    inter=intersection(intersection(primes[0],primes[1],x),primes[2],x)
    assert S.groebner(inter,*x).polys==S.groebner(ideal,*x).polys
    dependencies=['verify_fivefold_e_resonance.py','verify_fivefold_ef_global.py',
        'verify_fivefold_f_minus_component.py','verify_fivefold_f_zero_resonance.py',
        'verify_fivefold_ef_moduli.py','verify_fivefold_ef_strata.py','polyvectors.py']
    return {'date':'2026-12-08','version':'v0.45','field':'Q(sqrt(3)); complete over C',
        'u_zero':zdata,'u_nonzero_normalized_to_one':odata,
        'polynomial_surface_z_then_w_coefficients':SURFACE,
        'actual_shared_axes_verified':True,'regular_component_witnesses':samples,
        'global_identification':transport,'reflection_matrix':G.matrix_encode(reflection),
        'reflection_full_Euler_identity_verified':True,
        'all_nonzero_u_follow_from_existing_grading_action':True,
        'u_nonzero_entire_completion':'C[[s1,...,s14,x,y]]/(xy)',
        'u_zero_entire_completion':'C[[s1,...,s13,x0,x1,x2,x3]]/(x0*x2,x0*x3,x1*x3)',
        'u_nonzero_all_global_components':['E','Eprime'],
        'u_zero_all_global_components':['E','Eprime','V'],
        'both_entire_rings_reduced_Cohen_Macaulay':True,
        'u_nonzero_Hilbert_Samuel_multiplicity':2,'u_zero_Hilbert_Samuel_multiplicity':3,
        'u_zero_pairwise_intersection_dimensions':[14,14,13],
        'u_zero_triple_intersection_dimension':13,
        'no_embedded_associated_primes':True,'global_component_count_increase':0,
        'entire_ideal_proof':'actual clean curve/surface union; quadratic cokernel; simultaneous straightening and Nakayama',
        'finite_jet_stabilization_used':False,
        'source_sha256':{s:sha256((ROOT/'scripts'/s).read_bytes()).hexdigest() for s in dependencies}}

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true')
    args=parser.parse_args();result=compute()
    if args.write:CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:assert result==json.loads(CERTIFICATE.read_text())
    print('PASS: entire E +/- resonance germs; node and reduced three-surface chain; exactly E/Eprime and E/Eprime/V.')
