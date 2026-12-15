#!/usr/bin/env python3
"""Two components meeting in a node along the Omega_8 orbit of P1.
Verify polynomial curves, Schouten and obstruction ranks and transporters.
"""
from argparse import ArgumentParser
import json
import flint
import sympy as S
from verify_fivefold_omega8_samples import E, V, P, Q, L, lie, F, raw, ranks
from verify_fivefold_omega8_transverse import bracket, verify
import verify_intrinsic_orbit_action as A

CERTIFICATE = Q.CERTIFICATE.with_name("fivefold_nonvertical_p1.json")
w = S.symbols("w")
W = S.Symbol("W")
R = S.Rational
r, a, b = S.symbols("r a b", nonzero=True)
u, v, h, m = S.symbols("u v h m")
D = w**2 + 13*w - 88
B = 13*w - 528
C = 4*w**3 - 297*w**2 - 675*w + 4752
shared = {55:-1,86:-R(1,2),88:R(5,2),99:-R(5,2),104:R(5,2),
          105:R(7,32),106:R(1,4),119:R(1,2)}
q = shared | {32:-D,48:-3*(w-2)**2,51:w-R(7,2),53:R(11,2)-5*w,83:2*w-7,
     94:w-R(1,2),101:w-R(1,2),103:-(2*w**2+7*w-32)/64,108:(1-w)/32,
     110:-R(1,32),122:(w+1)/32,124:-R(1,32)}
t = shared | {32:-B/6,48:2*(w-6),51:(w-21)/6,53:(33-5*w)/6,83:(w-21)/3,
     94:(7*w-3)/6,101:(7*w-3)/6,103:(192-7*w)/384,108:(6-w)/192,
     110:(6-w)/(64*(w-3)),115:-48*w/B,122:-(C+36*w*(w-54))/(288*B),
     124:-C/(96*(w-3)*B)}
q, t = [{i:S.sympify(v) for i,v in row.items()} for row in (q,t)]


def encode(row):
    return {str(i):str(x) for i,x in sorted(row.items()) if x}


def zero(x):
    assert S.cancel(x) == 0


def move():
    p = raw("P1")
    data = verify("P1")
    curve = {i:R(str(x)) for i,x in p.items()}
    for name, scale in [("X",w),("Y",-w*w/2)]:
        for i,y in data[name]:
            curve[i] = curve.get(i,0)+scale*R(y)
    g = S.eye(5)
    g[2,0] = -R(7,2)-w
    g[3:,:2] = S.Matrix([[20,-4],[-4,5]])
    T = S.diag(1,2)*S.Matrix([[1,1],[1,-1]])
    g = g*S.diag(T,S.eye(1),T.inv().T)
    out = A.pullback(5,g,curve)
    for i in range(126):
        zero(out.get(i,0)-q.get(i,0))
    return [[str(v) for v in row] for row in g.tolist()]


def generic(row,den):
    ctx = flint.fmpq_mpoly_ctx.get(("w",))
    coeff = {i:ctx.from_dict({k:F(str(v)) for k,v in
        S.Poly(S.cancel(x*den),w).terms()}) for i,x in row.items()}
    z = V.combine(coeff,E)
    assert not bracket(z,z)
    # The stabilizer generators N=E04+E13 and M=E23.
    for pos in [[(0,4),(1,3)],[(2,3)]]:
        g = S.eye(5)
        for i,j in pos:
            g[i,j] = W
        moved = A.pullback(5,g,row)
        for i in range(126):
            zero(moved.get(i,0)-row.get(i,0))
    return encode(row)


def point(row, at, prime=False):
    co = {i:F(str((x.diff(w) if prime else x).subs(w,at))) for i,x in row.items()}
    return V.combine({i:x for i,x in co.items() if x}, E)


def test(row, at):
    z = point(row,at)
    orbit = [P.sparse_column(P.lie_derivative(d,z)) for d in lie]+[P.sparse_column(z)]
    ev = [{k:v for k,v in col.items() if not any(k[1])} for col in orbit]
    jac = [bracket(z,e) for e in E]
    T = orbit + [P.sparse_column(point(row,at,True))]
    res = dict(G=ranks(orbit[:-1]),H=ranks(orbit),ev=ranks(ev),jac=ranks(jac),
               sat=ranks(T))
    if at==0:
        assert not P.sparse_column(P.badd(z,point(t,0),-1))
        x, y = point(q,0,True), point(t,0,True)
        res["frame"] = ranks(T+[P.sparse_column(y)])
        res["obstruction"] = ranks(jac+[bracket(x,y)])
        assert [c["rank"] for c in res.values()] == [13,14,8,110,15,16,111]
    else:
        assert [c["rank"] for c in res.values()] == [13,14,10,111,15]
    return res


def transport(row):
    z = S.diag(a,b,r,1/a,1/b)
    z[2,1], z[0,3], z[1,4], z[2,4] = h,a*u,b*v,m
    source = A.pullback(5,z,row)
    target = {i:x.subs(w,W) for i,x in row.items()}
    eq = {i:S.factor(a*b*source.get(i,0)-target.get(i,0))
          for i in sorted(set(source)|set(target))}
    assert source[55] == -1/(a*b)
    zero(eq[105]-R(7,32)*(1/(a*r)-1))
    zero(eq[32]-(a*a*row[32]/r**2-target[32]))
    zero(source.get(115,0)-row.get(115,0)*b/a**3)
    mat = S.Matrix([[-7,2,-3],[11,-10,7],[-1,2,-5]]) if row is q else S.Matrix(
        [[-21,1,-9],[33,-5,21],[-3,7,-15]])
    vec = mat*S.Matrix([b-r,b*w-r*W,h])
    for i,j in enumerate([51,53,94]):
        zero((2 if row is q else 6)*r*eq[j]-vec[i])
    cases = [(1,w,0)]
    if row is q:
        assert mat.det()==-192
    else:
        assert mat.rank()==2 and mat*S.Matrix([-1,6,3])==S.zeros(3,1)
        l = S.symbols("l")
        zero(eq[48].subs({b:l*r,W:l*(w+6)-6,h:3*r*(1-l)})+2*(l-1)*(l*w-6))
        cases.append((6/w,36/w,3*r*(1-6/w)))
    result = []
    for scale, end, shift in cases:
        sol = {b:r*scale,a:1/r,h:shift,W:end}
        power = S.factor(row[32]/row[32].subs(w,end))
        for i,key in [(110,v),(124,u),(106,m)]:
            y = S.cancel(eq[i].subs(sol))
            lead = S.factor(y.diff(key))
            assert lead != 0 and not lead.has(key)
            # Over Q(w), only a nonzero monomial in r may be inverted.
            assert all(len(S.Poly(f,r).terms())==1 for f in lead.as_numer_denom())
            sol[key] = S.factor(-y.subs(key,0)/lead)
        for i,e in eq.items():
            y = S.cancel(e.subs(sol))
            top, bottom = y.as_numer_denom()
            assert len(S.Poly(bottom,r).terms())==1
            assert S.rem(top,r**4-power,r)==0
        if end == w:
            for val in (1,S.I):
                out = z.subs(sol).subs(r,val)
                assert (out*out-val**2*S.eye(5)).applyfunc(S.cancel)==S.zeros(5)
        result.append(dict(scale=str(scale),target=str(end),r4=str(power),
                           solution={str(k):str(x) for k,x in sol.items()}))
    return result


def compute():
    return dict(frame=move(),first=generic(q,1),second=generic(t,(w-3)*B),
                origin=test(q,0),first_at_one=test(q,1),second_at_one=test(t,1),
                first_transport=transport(q),second_transport=transport(t))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = compute()
    if args.write:
        CERTIFICATE.write_text(json.dumps(result,indent=2)+"\n")
    else:
        assert json.loads(CERTIFICATE.read_text())==result
    print("PASS: P1 gives a node, two smooth generic components and orbit criteria.")
