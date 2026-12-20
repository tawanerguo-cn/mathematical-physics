"""Check the homogeneous H factor as an identity of b-polynomials, not samples."""
from v20rhard_end import *
def homogeneous_check(e,T):
    _,pairs,h=group(e)
    if not h:return 0
    idx=sorted(set(e));K=len(h);mon=0
    for ((a,c,d),v),q in T.items():
        if any(v[-K:]):continue
        p=2*(d-1)-(len(e)+4-a-c)-sum(v[t+2]for t,i in enumerate(idx)if i in pairs)
        assert p>=0
        for powers in product(range(p+1),repeat=K):
            if sum(powers)>p:continue
            coefficient=factorial(p)//factorial(p-sum(powers))//prod(factorial(i)for i in powers)
            assert T[(a,c,d),v[:-K]+powers]==q*coefficient
            mon+=1
    assert mon==len(T),(e,mon,len(T))
    return mon
def testpoint(D,S,b,X):
    val=[pp(k)(*X)for k in Set(D).keys]
    rates=[int(D[k][0,0])for k in Set(D).keys]
    base=prod(x**(b*d)for x,d in zip(val,rates))
    return {c:base*sum(p(b)*prod(x**j for x,j in zip(val,u))for u,p in E.items())for c,E in S.items()}
def nested_check(key,T,j):
    D,S,s,order,fu=precompute(key,T,j,True)
    plan=orbits()[key]['modes'][j]
    F,B,order,q=nested(key,D,S,order,plan)
    if 'nested'not in q:return None
    i,l=q['nested']
    for b in (1,-2):
        X=[Q(t+7+b,t+3)for t in range(12)]
        Y=X.copy();Y[i]*=(1+X[l])
        before=testpoint(D,S,b,Y);after=testpoint(F,B,b,X)
        assert set(before)==set(after)and all(after[c]==(1+X[l])*v for c,v in before.items())
    return dict(key=key,branch=j,colors=sorted(S),points=2)
def run():
    ids=[k for k in orbits()if path(k).exists()and json.loads(path(k).read_bytes()).get('homogeneous')]
    raw,info=prepare(ids);out={};checked=[]
    for k in ids:
        X=source(k,raw.pop(k))
        n=sum(homogeneous_check(e,T)for (e,c),T in X.items())
        if k in(288,525,612):
            for j in range(len(orbits()[k]['modes'])):
                w=nested_check(k,X,j)
                if w:checked.append(w)
        out[k]=n;print('checked',k,n,flush=True)
    obj=dict(orbit_source_monomials=out,terms=sum(out.values()),nested=checked)
    save(results/'v20rhard_hom_check.json',obj)
if __name__=='__main__':run()
