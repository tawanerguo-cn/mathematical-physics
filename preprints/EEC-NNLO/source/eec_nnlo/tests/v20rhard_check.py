"""Verify the entire ordinary-region support and sample contractions.
No call to v20kernel.family(), to avoid caching the million-row input.
"""
from v20rhard_knot import *
from v20rhard_scan import cacheclear
from v20kernel import Family,fall
from hashlib import sha256
def verify_order(F,active,order):
    order=tuple(order)
    assert sorted(order)==list(active)
    counts=[];flags_count=0
    for l,j in enumerate(order):
        assert all(deg(k)[j]<=1 and all(q>0 for a,q in k)for k in F)
        roots=[split(k,j)for k in F if deg(k)[j]]
        assert roots
        for group0 in flags(roots,order[l+1:]):
            assert all(c==1 for j,c in group0)
            flags_count+=len(group0)
        counts.append(len(roots))
        F=reduce1(F,j)
    assert not F
    return counts,flags_count
def support():
    U=json.loads((results/'v20rhard_scan.json').read_text(encoding='utf8'))['rows']
    K=json.loads((results/'v20rhard_fold.json').read_text(encoding='utf8'))['rows']
    cnt=Counter();stats=Counter();scanned=connected()
    assert len(scanned)==len(U)==497
    for j,(i,r)in enumerate(U.items()):
        e=tuple(r['masks'])
        assert scanned[int(i)]==dict(masks=e,count=r['count'])
        if j%32==0:cacheclear()
        if 3 in e:
            assert r['kind']=='scaleless';cnt['scaleless']+=1;continue
        if i not in K:
            cnt['direct']+=1
            assert r['kind']=='MZV'
            C=chart(e,r['gauge'])
            m,h=verify_order(C['polys'],C['active'],r['order'])
            assert m==r['roots'] and prod(m)==r['cost']
            stats['direct_unit_letters']+=h
            continue
        cnt['folded']+=1
        assert K[i]['masks']==list(e)and r['kind']=='unresolved'
        assert [tuple(u['knots'])for u in K[i]['fold']]==list(knots(e))
        for B in blocks(e):
            assert not {1,2}<=set(k&3 for k in B)
        for v in K[i]['fold']:
            assert v['kind']=='MZV'
            P=tuple(v['knots'])
            C=Folded(e,P,v['gauge'])
            cnt['fused'if C.fused else 'separate']+=1
            m,h=verify_order(C.F['polys'],C.active,v['order'])
            assert m==v['roots']and prod(m)==v['cost']
            stats['folded_unit_letters']+=h
            if C.fused:
                O=Folded(e,P,v['gauge'],shifted=True)
                m,h=verify_order(O.F['polys'],O.active,v['order'])
                stats['auxiliary_unit_letters']+=h
    return dict(**cnt,**stats)
def partials():
    """Direct exact comparison of the repeatedly differentiated pole formula."""
    tot=0
    for B in {(tuple(k&3 for k in q))for e in connected().values()for q in blocks(e['masks'])
              if len(q)>=2 and not {1,2}<=set(k&3 for k in q)}:
        for K in product((1,2,3),repeat=len(B)):
            a,b,p,r=map(Q,(3,5,7,11))
            l={v:(v&1)*a+(v>>1)*b for v in B}
            f=prod(Q(factorial(k-1))/(p+r*l[v])**k for k,v in zip(K,B))
            g=Q(0)
            for u in B:
                for c,h,A,D,W in diff(B,u,K):
                    g+=c*factorial(h-1)/((p+r*l[u])**h*(r*a)**A*(r*b)**D*(r*(a+b))**W)
            assert f==g,(B,K,f,g)
            tot+=1
    return tot
def reference(e,L,N,pt,b):
    """Use the unscaled generic Family expansion of D^(2+b) K^(-3-2b)."""
    F=Family('RR',e,L);R=1+pt[0]+pt[1]
    M=[x/R for x in pt[2:]]
    @lru_cache(None)
    def val(k,m,x):
        return F.s[k][m](*pt[:2],Q(x),*M,Q(1))
    D=val(2,ZERO,0);T=val(3,ZERO,0);V=val(3,ZERO,1)-T
    H=[Q(0)]*(N+1)
    for c,j,i,l,w,_,_,f in F.expanded():
        co=w*b**j*fall(2+b,i)*fall(-3-2*b,l)*D**(2+b-i)
        P=Poly([co])
        for k,m in f:
            z=val(k,m,0)
            P*=Poly([z,val(k,m,1)-z])
        r=3+2*b+l
        for n in range(N+1):
            H[n]+=sum(P[j]*(-1)**(n-j)*comb(r+n-j-1,n-j)*V**(n-j)/T**(r+n-j)for j in range(n+1))
    return [u/R**(1+3*b+len(e))for u in H]
def source_test(e,L,N):
    M=sorted(set(e))
    C=chart(e,tri='none',full=True)
    pts=[tuple(Q(i+t+2,2*i+t+3)for i in range(2+len(M)))for t in (0,2)]
    ts=[numerator(e,L,n)for n in range(N+1)]
    for b,pt in zip((1,3),pts):
        orig=reference(e,L,N,pt,b)
        Z=dict(zip(M,pt[2:]))
        Y=pt[:2]+tuple(Z[k]for k in C['keys'])+(Q(0),)*(10-len(M))
        R,A,B,D,H=(p(*Y)for p in C['factors'])
        for n,T in enumerate(ts):
            val=R**(4+2*b)*sum(p(b)*prod(u**k for u,k in zip(pt,v))/
                 (A**(a+2*b)*B**(c+2*b)*D**(d+b))for ((a,c,d),v),p in T.items())
            assert val==orig[n],(e,n,b,val,orig[n])
    return dict(masks=e,records=len(L),max_n=N,points=len(pts),exact=True)
def main():
    p=support();print('paths',p,flush=True)
    d=partials();print('partial fractions',d,flush=True)
    tests=[]
    for i,e,L in data([187,510,626]):
        N={187:1,510:0,626:2}[i]
        q=source_test(e,[v for v in L if v[0]==L[0][0]],N)
        tests.append(dict(i=i,**q));print('source',i,N,flush=True)
    raw=(results/'v20rhard_samples.json').read_bytes()
    samples=json.loads(raw)['rows']
    assert {r['i']for r in samples}=={187,192,222,510,561,584,626}
    extra=(results/'v20rhard_n2.json').read_bytes()
    q,=json.loads(extra)['rows']
    assert (q['i'],q['n'],q['c'],q['records'])==(626,2,2,60)
    samples.append(q)
    checks=0
    for r in samples:
        for ref in r.get('crosschecks',[]):
            checkeq(r,ref['check']);checks+=1
        if 'branches'in r:
            t=defaultdict(int)
            for q in r['branches']:
                for j,x in q['b'].items():t[j]+=sy.sympify(x)
            checkeq(r,{'b':t})
    out=dict(support=p,inverse_laplace_identities=d,source_tests=tests,complete_rows=len(samples),
             samples_sha256=sha256(raw).hexdigest(),n2_sha256=sha256(extra).hexdigest(),crosschecks=checks)
    (results/'v20rhard_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('passed',checks,flush=True)
if __name__=='__main__':main()
