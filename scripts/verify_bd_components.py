"""Exact A4 r-matrix families, component certificates, and an outside witness.

Default: regenerate and compare with certificates/bd_components.json.
--write-certificate: write that reproducible certificate.

The 17 recorded r-type components have pairwise distinct nonzero weight
supports modulo D5. Together with the Gaussian component they give 18
explicit components. The Cremmer--Gervais witness is outside their union,
so there are at least 19 components; exhaustiveness is not asserted.
All polynomial identities and linear algebra use exact arithmetic.
"""
import json
from itertools import combinations,permutations,combinations_with_replacement
from fractions import Fraction
from math import lcm
from argparse import ArgumentParser
from pathlib import Path
import polyvectors as P
from verify_components import minor_certificate, PRIME

TORAL=[P.wedge(P.vectors[i],P.vectors[j]) for i,j in combinations(range(20,24),2)]

def admissible_maps():
    out=[]
    for k in range(4):
        for domain in combinations(range(4),k):
            for image in permutations(range(4),k):
                if any((abs(a-b)==1)!=(abs(c-d)==1)
                       for a,c in zip(domain,image) for b,d in zip(domain,image)):
                    continue
                tau=dict(zip(domain,image));bad=False
                for a in domain:
                    seen=set();x=a
                    while x in tau:
                        if x in seen:
                            bad=True;break
                        seen.add(x);x=tau[x]
                if not bad:out.append(tau)
    return out


def bd_bivector(tau):
    """Skew standard r minus twice the BD positive-root cross terms."""
    R=P.standard();terms=[]
    for i,j in combinations(range(5),2):
        a,b,sign=i,j,1
        while all(k in tau for k in range(a,b)):
            path=[tau[k] for k in range(a,b)]
            if len(path)>1 and path[0]>path[-1]:sign*=(-1)**(len(path)-1)
            a,b=min(path),max(path)+1
            R=P.badd(R,P.wedge(P.vf(j,i),P.vf(a,b)),-2*sign)
            terms.append([j,i,a,b,-2*sign])
    return R,terms


def affine_solve(rows,n):
    """Return constant solution and a rational basis of the kernel."""
    piv={}
    for r0 in rows:
        r=list(map(Fraction,r0))
        for i,u in sorted(piv.items()):
            if r[i]:
                c=r[i];r=[a-c*b for a,b in zip(r,u)]
        i=next((i for i in range(n) if r[i]),None)
        if i is None:
            if r[n]:raise ValueError('inconsistent affine system')
            continue
        c=r[i];r=[a/c for a in r];piv[i]=r
    free=[i for i in range(n) if i not in piv]
    x=[[Fraction(0) for _ in range(1+len(free))] for i in range(n)]
    for k,i in enumerate(free):x[i][k+1]=Fraction(1)
    for i,r in sorted(piv.items(),reverse=True):
        x[i][0]=r[n]
        for j in range(i+1,n):
            if r[j]:x[i]=[a-r[j]*b for a,b in zip(x[i],x[j])]
    return [[x[i][k] for i in range(n)] for k in range(1+len(free))]


def add_torus(base,coefficients):
    for a,T in zip(coefficients,TORAL):base=P.badd(base,T,a)
    return base


def family(tau):
    R,terms=bd_bivector(tau)
    J=P.sparse_column(P.linearized(R,R));assert all(c%2==0 for c in J.values())
    C=[P.sparse_column(P.linearized(R,T)) for T in TORAL]
    inds=sorted(set(J).union(*(set(c) for c in C)))
    solutions=affine_solve([[c.get(r,0) for c in C]+[-J.get(r,0)//2] for r in inds],6)
    # Independently match the manuscript's normalized Cartan equations:
    # iota_(alpha_tau(i)-alpha_i)(s0) = h_i + h_tau(i), and zero for
    # every homogeneous solution.  H_k=E_kk-E_44, with zero-based indices.
    toral_pairs=list(combinations(range(4),2))
    for i,j in tau.items():
        chi=[0]*5
        chi[j]+=1;chi[j+1]-=1;chi[i]-=1;chi[i+1]+=1
        values=[chi[k]-chi[4] for k in range(4)]
        rhs=[0]*5
        rhs[i]+=1;rhs[i+1]-=1;rhs[j]+=1;rhs[j+1]-=1
        for n,coefficients in enumerate(solutions):
            contraction=[Fraction(0) for _ in range(4)]
            for c,(a,b) in zip(coefficients,toral_pairs):
                contraction[b]+=c*values[a]
                contraction[a]-=c*values[b]
            expected=rhs[:4] if n==0 else [0]*4
            assert contraction==expected, 'Normalized Cartan contraction failed.'
    L=[];scales=[]
    for i,c in enumerate(solutions):
        den=lcm(*(a.denominator for a in c));scales.append(den)
        start=P.badd([{} for _ in P.pairs],R,den) if i==0 else [{} for _ in P.pairs]
        L.append(add_torus(start,[int(a*den) for a in c]))
    assert all(not any(P.linearized(A,A)) for A in L)
    assert all(not any(P.linearized(A,B)) for A,B in combinations(L,2))
    return L,terms,solutions,scales


DIHEDRAL=[tuple((sign*i+k)%5 for i in range(5)) for sign in (1,-1) for k in range(5)]
DEFAULT_CERTIFICATE=Path(__file__).resolve().parents[1]/'certificates'/'bd_components.json'


def weights_of_terms(terms):
    weights=set()
    assert len({tuple(t[:4]) for t in terms})==len(terms)
    for i,j,k,l,c in terms:
        w=[0]*5
        w[i]+=1;w[j]-=1;w[k]+=1;w[l]-=1
        assert sum(w)==0 and sum(a*a for a in w)>2
        # In particular this weight is neither zero nor a root of sl(5).
        weights.add(tuple(w))
    return sorted(weights)


def support_key(weights):
    keys=[]
    for permutation in DIHEDRAL:
        transformed=[]
        for w in weights:
            z=[0]*5
            for i in range(5):z[permutation[i]]=w[i]
            transformed.append(tuple(z))
        keys.append(tuple(sorted(transformed)))
    return min(keys)


def torus_data(tau):
    equations=[]
    for i,j in tau.items():
        a=[0]*5
        a[j]+=1;a[j+1]-=1;a[i]-=1;a[i+1]+=1
        equations.append(a)
    nullspace=affine_solve([a+[0] for a in equations]+[[1]*5+[0]],5)[1:]
    h=4-len(tau)
    assert len(nullspace)==h
    weights=list(zip(*nullspace))
    # Distinct weights on V say that this torus has centralizer equal to T.
    assert len(set(weights))==5
    return {'annihilator_rows':equations,
            'lie_algebra_basis':[[str(a) for a in row] for row in nullspace],
            'regular':True,'dimension':h}


def pfaffian_family_check(L):
    """True exactly when all cubic coefficients of the family Pfaffian vanish."""
    all_zero=True
    for i,j,k in combinations_with_replacement(range(len(L)),3):
        A,B,C=L[i],L[j],L[k]
        mixed=P.bivector_pfaffian(P.badd(P.badd(A,B),C))
        for U,V in [(A,B),(A,C),(B,C)]:
            mixed=P.add(mixed,P.bivector_pfaffian(P.badd(U,V)),-1)
        for U in [A,B,C]:
            mixed=P.add(mixed,P.bivector_pfaffian(U))
        if mixed:
            all_zero=False
            break
    return all_zero


def chosen_point(L):
    coefficients=[1,7,11,17,23,29,31][:len(L)]
    pi=[{} for _ in P.pairs]
    for c,Q in zip(coefficients,L):pi=P.badd(pi,Q,c)
    return pi,coefficients


def numeric_rank_witness(pi):
    point=[1,2,3,5,7,11]
    M=[[P.evaluate(P.entry(pi,i,j),point) for j in range(6)] for i in range(6)]
    for n in (6,4,2):
        for inds in combinations(range(6),n):
            pf=P.pfaffian([[M[i][j] for j in inds] for i in inds])
            if pf:
                return {'point':point,'rank_lower_bound':n,
                        'indices':list(inds),'pfaffian':pf}
    raise AssertionError('No nonzero rank witness at the selected point.')


def component_certificate(tau):
    L,terms,solutions,scales=family(tau)
    h=4-len(tau)
    assert len(L)==1+h*(h-1)//2
    dim=24+len(L)-h
    pi,coefficients=chosen_point(L)
    assert not any(P.linearized(pi,pi))
    jacobi=minor_certificate([P.sparse_column(P.linearized(pi,Q)) for Q in P.B])
    assert jacobi['rank_mod_prime']==252-dim
    orbit=[P.lie_derivative(F,pi) for F in P.vectors]
    orbit_cert=minor_certificate([P.sparse_column(Q) for Q in orbit])
    assert orbit_cert['rank_mod_prime']==24-h
    family_cert=minor_certificate([P.sparse_column(Q) for Q in orbit+L])
    assert family_cert['rank_mod_prime']==dim
    rank_witness=numeric_rank_witness(pi)
    pf_zero=pfaffian_family_check(L) if rank_witness['rank_lower_bound']<6 else False
    assert rank_witness['rank_lower_bound']==6 or (rank_witness['rank_lower_bound']==4 and pf_zero)
    td=torus_data(tau)
    for w in weights_of_terms(terms):
        assert all(sum(Fraction(x)*a for x,a in zip(hrow,w))==0
                   for hrow in td['lie_algebra_basis'])
    result={'tau_one_based':[[i+1,j+1] for i,j in tau.items()],
            'dimension':dim,'global_rank':rank_witness['rank_lower_bound'],
            'torus':td,'cross_terms_zero_based':terms,
            'cartan_affine_solutions':[[str(a) for a in row] for row in solutions],
            'basis_denominators':scales,'point_coefficients':coefficients,
            'weight_support':weights_of_terms(terms),
            'dihedral_support_key':support_key(weights_of_terms(terms)),
            'jacobi':jacobi,'orbit':orbit_cert,'family':family_cert,
            'rank_witness':rank_witness,'family_cubic_pfaffian_zero':pf_zero}
    print('Component',result['tau_one_based'] or 'standard',
          'dimension',dim,'rank',result['global_rank'],flush=True)
    return result


def rational_kernel(columns):
    """Sparse exact elimination with input-column relations retained."""
    pivots={};relations=[]
    def subtract(a,b,scale):
        for k,x in b.items():
            z=a.get(k,0)-scale*x
            if z:a[k]=z
            elif k in a:del a[k]
    for i,col in enumerate(columns):
        v={r:Fraction(c) for r,c in col.items() if c}
        relation={i:Fraction(1)}
        while v:
            r=min(v)
            if r not in pivots:
                c=v[r]
                v={s:a/c for s,a in v.items()}
                relation={j:a/c for j,a in relation.items()}
                pivots[r]=(v,relation)
                break
            c=v[r]
            u,old_relation=pivots[r]
            subtract(v,u,c);subtract(relation,old_relation,c)
        else:
            denominator=lcm(*(a.denominator for a in relation.values()))
            relations.append({j:int(a*denominator) for j,a in relation.items()})
    return len(pivots),relations


def combine_columns(columns,coefficients):
    out={}
    for i,c in coefficients.items():
        for r,a in columns[i].items():
            z=out.get(r,0)+c*a
            if z:out[r]=z
            elif r in out:del out[r]
    return out


def outside_witness():
    tau={0:1,1:2,2:3}
    L,terms,solutions,scales=family(tau)
    assert len(L)==1
    pi=L[0]
    assert not any(P.linearized(pi,pi))
    J=[P.sparse_column(P.linearized(pi,Q)) for Q in P.B]
    jacobi=minor_certificate(J)
    assert jacobi['rank_mod_prime']==226
    orbit=[P.lie_derivative(F,pi) for F in P.vectors]
    orbit_cert=minor_certificate([P.sparse_column(Q) for Q in orbit])
    assert orbit_cert['rank_mod_prime']==23
    family_cert=minor_certificate([P.sparse_column(Q) for Q in orbit+L])
    assert family_cert['rank_mod_prime']==24
    # Exact 26-dimensional kernel image is needed to assert tangent dim = 26,
    # not just the upper bound from a nonzero 226-minor modulo a prime.
    rational_rank,relations=rational_kernel(J)
    assert rational_rank==226 and len(relations)==50
    B=[P.sparse_column(Q) for Q in P.B]
    images=[combine_columns(B,r) for r in relations]
    image_rank,selected,_=P.rank_columns(images,p=PRIME,keep_certificate=True)
    assert image_rank==26
    selected_relations=[relations[i] for i in selected]
    assert all(not combine_columns(J,r) for r in selected_relations)
    kernel_cert=minor_certificate([combine_columns(B,r) for r in selected_relations])
    assert kernel_cert['rank_mod_prime']==26
    rank_witness=numeric_rank_witness(pi)
    assert rank_witness['rank_lower_bound']==6
    result={'tau_one_based':[[i+1,j+1] for i,j in tau.items()],
            'cross_terms_zero_based':terms,
            'cartan_affine_solutions':[[str(a) for a in row] for row in solutions],
            'basis_denominators':scales,'torus':torus_data(tau),
            'jacobi':jacobi,'orbit':orbit_cert,'family':family_cert,
            'rank_witness':rank_witness,'rational_jacobi_rank':rational_rank,
            'kernel_relations':[[[i,c] for i,c in sorted(r.items())]
                                for r in selected_relations],
            'kernel_image':kernel_cert,'poisson_tangent_dimension':26,
            'containing_component_dimension_bounds':[24,26]}
    print('Outside witness: rank 6, orbit dimension 23, tangent dimension 26.',flush=True)
    return result


def compute():
    maps=admissible_maps()
    assert [sum(len(t)==k for t in maps) for k in range(4)]==[1,12,16,4]
    groups={}
    for tau in maps:
        _,terms=bd_bivector(tau)
        key=(len(tau),support_key(weights_of_terms(terms)))
        groups.setdefault(key,[]).append(tau)
    assert [sum(k[0]==m for k in groups) for m in range(4)]==[1,4,12,4]
    representatives=[ts[0] for (m,_),ts in groups.items() if m<=2]
    components=[component_certificate(tau) for tau in representatives]
    assert len(components)==17
    keys=[tuple(tuple(w) for w in r['dihedral_support_key']) for r in components]
    assert len(set(keys))==17
    assert all(r['torus']['dimension']>=2 for r in components)
    cg=outside_witness()
    return {'schema_version':1,'prime':PRIME,
            'admissible_map_counts_by_domain_size':[1,12,16,4],
            'dihedral_support_class_counts':[1,4,12,4],
            'admissible_maps_one_based':[[[i+1,j+1] for i,j in t.items()] for t in maps],
            'components':components,'outside_witness':cg}


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--certificate',type=Path,default=DEFAULT_CERTIFICATE)
    parser.add_argument('--write-certificate',action='store_true')
    args=parser.parse_args()
    actual=json.loads(json.dumps(compute()))
    if args.write_certificate:
        args.certificate.parent.mkdir(parents=True,exist_ok=True)
        args.certificate.write_text(json.dumps(actual,ensure_ascii=False,
                                               separators=(',',':'))+'\n')
        print('BD certificate generated:',args.certificate)
    else:
        expected=json.loads(args.certificate.read_text())
        assert actual==expected,'Stored BD certificate differs from the recomputed certificate.'
        print('Stored BD certificate matched exactly:',args.certificate)


if __name__=='__main__':
    main()
