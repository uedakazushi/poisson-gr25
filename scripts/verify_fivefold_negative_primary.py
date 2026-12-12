#!/usr/bin/env python3
"""Primary model on the negative slant and negative axis (v0.62).

Work at the regular two-parameter family through S_-. Determine the
coefficient functions over Q(t), with no conjugation by a pole at t=0.
Completeness of the primary model uses the manuscript's multiplicity,
free basis, weight and gluing arguments.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S
import verify_fivefold_pa_rays as PA
import verify_fivefold_qstar_negative_local as A
import verify_fivefold_ga_artin_invariants as INV

G, N, O = A.G, A.N, A.O
P, V, L, F = A.P, A.V, A.L, A.F
K, t, x, y, z = A.K, A.a, A.x, A.y, A.z
ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/fivefold_negative_primary.json'
NEGATIVE = ROOT/'certificates/fivefold_s45_boundary.json'
MONOMIALS = [(1,0,1),(0,1,1),(3,0,0),(2,1,0),(1,2,0),(0,3,0)]
ROWS = [(4,(0,1,0,0,1,0)),(10,(0,0,0,1,0,0)),(11,(0,0,0,0,1,0))]


def at_zero(c):
    denominator = c.denom.evaluate(0,0)
    assert denominator
    return F(str(c.numer.evaluate(0,0)))/F(str(denominator))


def specialize(row):
    return {i:at_zero(c) for i,c in row.items() if at_zero(c)}


def family_data(E,lie):
    """Check both points and the orbit/normal/image splitting at S_-."""
    old = json.loads(PA.CERTIFICATE.read_text())['ray_germs']['negative_slant']
    row = A.canonical_family()
    point = specialize(row)
    star = dict(point)
    L.accumulate(star,{105:F(2,3),115:F(1)},F(1))
    assert star == PA.decode(json.loads(NEGATIVE.read_text())['negative_axis_point_Euler'])
    old_family = N.family(t,K.one)
    for i,c in row.items():
        assert old_family[i] == c
    assert set(old_family)-set(row) == {105,115}
    q0,D0,_,orbit,normals,report = G.linear_data(point,E,lie)
    assert report == old['full_linear_data']
    assert len(D0) == 108
    velocity = specialize({i:c.diff(t) for i,c in row.items()})
    rem,solution = orbit.solve(velocity)
    assert not rem and {i:c for i,c in solution.items() if i>=16} == {20:F(-1)}
    assert normals[3] == {105:F(2,3),115:F(1)}
    assert [max(r) for r in normals[:3]] == [107,109,111]
    assert all(set(r)-set(D0.selected)=={j} and r[j]==1
               for r,j in zip(normals[:3],[107,109,111]))
    weights = json.loads(PA.P1.INPUT.read_text())['torus_weight_data']['all126_Euler_weights']
    weights = [(3*j-i)//2 for i,j in weights]
    assert {weights[i] for i in row} == {0}
    assert [{weights[i] for i in n} for n in normals] == [{2},{1},{1},{-1},{0}]
    # A torus-equivariant direct sum at the origin of the affine axis.
    return row,D0,normals,{'S_minus':O.G.encode(point),'q_minus':O.G.encode(star),
            'image_Euler_indices':D0.selected,'image_pivot_rows':list(map(str,sorted(D0.pivots))),
            'velocity':O.G.encode(velocity),'velocity_in_orbit_and_normals':O.G.encode(solution),
            'axis_tangent':O.G.encode(normals[3]),'normal_weights':[2,1,1,-1,0],
            'coordinate_change':'x=18*b+c, y=c, z=theta-17*c^2/36, t=-e mod square'}


def cubic_data(E,row,D0,normals):
    """Compute just the three specified residual rows, over Q(t)."""
    q = V.combine(row,E)
    assert not any(P.linearized(q,q))
    preferred = {k:j for j,k in enumerate(sorted(D0.pivots))}
    D = A.Span(key=lambda k:(0,preferred[k]) if k in preferred else (1,k))
    for i in D0.selected:
        D.add(P.sparse_column(P.linearized(q,E[i])),i)
    assert len(D)==108 and set(D.pivots)==set(preferred)
    # Intermediate Gaussian factors need not specialize. The projection
    # is regular by the nonsingular 108-row submatrix at t=0.
    normal = []
    for j,i in enumerate((107,109,111)):
        rem,lift = D.solve(P.sparse_column(P.linearized(q,E[i])))
        assert not rem
        n = {i:K.one}
        L.accumulate(n,lift,-K.one)
        assert specialize(n) == normals[j]
        normal.append(n)
    first = {}
    for v,n in zip(((x-y)/18,y),normal[1:]):
        L.accumulate(first,n,v)
    r1 = V.combine(first,E)
    rem,lift = D.solve(P.sparse_column(P.linearized(r1,r1)))
    assert not rem
    second = {i:-c/2 for i,c in lift.items()}
    L.accumulate(second,normal[0],z+17*y**2/36)
    r2 = V.combine(second,E)
    raw = P.sparse_column(P.linearized(r1,r2))
    # The left projection is determined by its pivot coordinates.
    # Only these output rows are needed for the full ideal argument.
    keep = set(ROWS)|set(preferred)
    active = {k:v for k,v in raw.items() if k in keep}
    for k in sorted(preferred):
        c = active.get(k,0)
        if c:
            L.accumulate(active,{j:v for j,v in D.pivots[k][0].items() if j in keep},-c)
    assert set(active)==set(ROWS)
    sp = A.Span()
    for key in ROWS:
        sp.add({MONOMIALS.index(m):v for m,v in active[key].items()},key)
    assert sorted(sp.pivots)==[0,1,2]
    # A product of pivots gives the minor up to sign. Its factors
    # separately can have zeroes and poles at t=0.
    minor = K.one
    for c in sp.divisors:
        minor *= c
    assert at_zero(minor)
    reduced = {}
    for k,(r,_) in sorted(sp.pivots.items(),reverse=True):
        r = r.copy()
        for i,s in reduced.items():
            if r.get(i): L.accumulate(r,s,-r[i])
        reduced[k] = r
    mat = [[-reduced[i].get(j,K.zero) for j in range(3,6)] for i in range(3)]
    values = [[str(at_zero(c)) for c in r] for r in mat]
    derivatives = [[str(at_zero(c.diff(t))) for c in r] for r in mat]
    assert values == [['-5/9','5/24','0'],['-5/36','-5/36','0'],['4','-5/2','0']]
    assert [r[2] for r in derivatives] == ['-63/8','-143/36','129/2']
    return {'projection_rows':list(map(str,ROWS)),
            'minor_up_to_sign_at_zero':str(at_zero(minor)),
            'normal_rows_sha256':[A.digest(n) for n in normal],
            'residual_sha256':A.digest(active),
            'variable_in_coefficient_strings':'a=t',
            'matrix_rows':['xz','yz','x^3'],'matrix_columns':['x^2*y','x*y^2','y^3'],
            'relation_matrix':[[str(c) for c in r] for r in mat],
            'value_at_zero':values,'derivative_at_zero':derivatives}


def special_algebra(data):
    """Cohen--Macaulay type, torsion and the transverse Artin invariant."""
    X,Y,Z = INV.x, INV.y, INV.z
    coeff = S.Matrix(data['value_at_zero']).applyfunc(S.Rational)
    deriv = S.Matrix(data['derivative_at_zero']).applyfunc(S.Rational)
    mon = S.Matrix([X**2*Y,X*Y**2,Y**3])
    p,q,f = coeff*mon
    dp,dq,df = deriv*mon
    assert S.Matrix([[coeff[0,1],deriv[0,2]],[coeff[2,1],deriv[2,2]]]).det()==-S.Rational(25,4)
    # Reduce the full ring by t+y. A multiple of y^4 by y and all
    # degree-four monomials with at least one x vanish in this section.
    rel = [Z**2, X*Z-p+Y*dp, Y*Z-q+Y*dq, X**3-f+Y*df,
           X**4,X**3*Y,X*X*Y**2,X*Y**3,Y**5]
    gb = S.groebner(rel,Z,X,Y,order='lex',domain=S.QQ)
    basis = [S.Integer(1),X,Y,Z,X**2,X*Y,Y**2,X**2*Y,X*Y**2,Y**3,Y**4]
    def vector(g):
        rem = S.Poly(gb.reduce(S.expand(g))[1],Z,X,Y)
        v = S.Matrix([rem.coeff_monomial(m) for m in basis])
        assert S.expand(sum(u*m for u,m in zip(v,basis))-rem.as_expr()) == 0
        return v
    assert S.Matrix.hstack(*[vector(g) for g in basis])==S.eye(11)
    stack = S.Matrix.vstack(*[S.Matrix.hstack(*[vector(m*u) for m in basis]) for u in (X,Y,Z)])
    assert stack.rank()==8 and all(stack.col(i).is_zero_matrix for i in (7,8,10))
    inv = INV.binary_invariants(X**3-f,p,q)
    assert (inv['I'],inv['J'])==(-S.Rational(125,676),0)
    root_first = S.cancel(df.subs({X:0,Y:1})/S.diff(X**3-f,X).subs({X:0,Y:1}))
    rho_first = S.cancel((dp+root_first*S.diff(inv['T'],X)).subs({X:0,Y:1})/
                         inv['H'].subs({X:0,Y:1})**2)
    j_first = S.cancel(rho_first*inv['s2']/inv['s1']**3)
    assert j_first == -S.Rational(16200,2197)
    return {'artinian_section_basis':list(map(str,basis)),'socle':['x^2*y','x*y^2','y^4'],
            'type':3,'nil_square_determinant':'-25/4','nil_quotient_torsion_exponents':[[1,1],[1,2],[]],
            'artin_invariants':{k:str(inv[k]) for k in ['discriminant','s1','I','J']},
            'root_derivative':str(root_first),'rho_derivative':str(rho_first),'J_derivative':str(j_first)}


def compute():
    E,_,_,lie = O.G.C.C.chart_model()
    row,D0,normals,info = family_data(E,lie)
    result = cubic_data(E,row,D0,normals)
    sources = [Path(__file__), Path(A.__file__), Path(N.__file__),Path(INV.__file__),
               PA.CERTIFICATE,NEGATIVE,PA.P1.INPUT]
    return {'version':'v0.62','date':'2026-12-12','field':'Q(t)',
            'source_sha256':{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
            'chart':info,'cubic':result,'special_algebra':special_algebra(result),
            'primary_model_by_manuscript':{
                'ambient':'C[[x,y,z,t]] with 14 smooth factors',
                'Ga':'(z^2,xz-P,yz-Q,x^3-F,(x,y)^4)',
                'S3':'(x,z,t)','intersection_ring':'C[[y]]/(y^4)',
                'same_full_germ_at_negative_slant_and_negative_axis':True}}


def main():
    parser = ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text()), 'certificate mismatch'
    print('PASS: negative slant and negative axis, primary model, type 3 and nil filtration')


if __name__ == '__main__':
    main()
