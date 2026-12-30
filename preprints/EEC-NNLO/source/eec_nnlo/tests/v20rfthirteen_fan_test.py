"""Source selection including regulator-only terms, and a finite shell check."""
import json,gzip
from collections import Counter,defaultdict
from v20rfour import group_rows
from v20rfamix_base import rows
from v20rfthirteen import cases,results,subset,Q,emit
from v20rfthirteen_fan import terms,partial,audit_group
from v20rfthirteen_children import children
def compare_analytic():
    den=results/'v20rfthirteen_fan.json'
    fan=json.loads(den.read_text('utf8'))
    units=0;records=0
    sources=iter(enumerate(cases()))
    extras=defaultdict(lambda:defaultdict(list))
    for idx,(I,J,P)in enumerate(group_rows(1,True)):
        if I not in ((13,15),(13,15,15)):continue
        T=defaultdict(lambda:defaultdict(list))
        for c,k,X,D,u,v,r in P:
            p=subset(I,D)
            if p is None:continue
            if r:extras[I,p,J][c].append((k,tuple(X),tuple(D),Q(u,v),idx))
            else:T[p][c].append((k,tuple(X),tuple(D),Q(u,v),idx))
        for p,U in sorted(T.items()):
            i,(key,data)=next(sources)
            assert (I,p,J)==key and data==U
            assert {str(c):len(w)for c,w in data.items()}==fan['rows'][str(i)]['count']
            units+=len(data);records+=sum(map(len,data.values()))
    assert next(sources,None)is None and records==396962 and units==867
    for tag in ('S','J','direct'):
        for idx,(I,J,l,P)in enumerate(rows(tag)):
            if I!=(13,15):continue
            for c,k,X,D,u,v,r in P:
                p=subset(I,D)
                if p is not None and r:extras[I,p,J][c].append((k,X,D,Q(u,v),idx))
    total=0
    for k,A in extras.items():
        T=audit_group(k,A)
        assert 'resonance'not in T,(k,T)
        total+=sum(map(len,A.values()))
    return dict(units=units,rows=records,analytic_nonconstant_rows=total,extra_geometries=len(extras))
def smoke():
    import sympy as sy
    from v20rfthirteen_powers import shell,bounds
    i,(k,U)=next((i,q)for i,q in enumerate(cases())if i==21)
    L=U[0]
    T,g=terms(k,L,1)
    Z,h=terms(k,L,0)
    assert not(T[0]-Z[0]) and g==h and any(T)
    r=partial(k,L,1)
    p0=shell(i,0,0);p1=shell(i,0,1)
    assert all(not sy.expand(p0[j]+p1[j]-w)for j,w in r.items())
    lower=bounds(k,U)['0']
    assert not any(w for j,w in r.items()if j<lower)
    return dict(i=i,color=0,n=len(L),first_shells=[str(v)for v in T],partial={j:str(q)for j,q in r.items()})
if __name__=='__main__':
    out=smoke()
    print(out,flush=True)
    out.update(compare_analytic())
    emit(results/'v20rfthirteen_check.json',out)

