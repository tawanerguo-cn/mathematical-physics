"""Independent tensor Gauss check on the original finite cone domains."""
from v20jric_audit4_exp import *
from math import fsum

@lru_cache(None)
def grids(dim,m):
    t,w=np.polynomial.legendre.leggauss(m)
    x=(t+1)/2;w=w/2
    return tuple(x.reshape(tuple(m if j==i else 1 for j in range(dim)))for i in range(dim)),prod(w.reshape(tuple(m if j==i else 1 for j in range(dim)))for i in range(dim))
def real(v):return int(v.numerator)/int(v.denominator)
@lru_cache(None)
def integral(a,L,m):
    if min(a)<0:
        i=next(i for i,k in enumerate(a)if k<0)
        assert a[i]==-2 and all(not t[i]for p,n in L for t,v in p)
        return -integral(a[:i]+a[i+1:],tuple((tuple((t[:i]+t[i+1:],v)for t,v in p),n)for p,n in L),m)
    X,W=grids(len(a),m)
    def mono(q):return prod(x**j for x,j in zip(X,q)if j)
    V=W*mono(a)
    for p,n in L:
        V*=sum(real(v)*mono(t)for t,v in p)**n
    return float(np.sum(V))
def verify(c):
    T=read(c)
    ref=json.loads((results/f'v20jric_audit4_{c}.json').read_text(encoding='utf8'))
    out={}
    for m in (16,24,32):
        rows0=defaultdict(list)
        for (N,j,b,k,a,L),v in T.items():
            rows0[''.join(map(str,N))].append(real(v)*integral(a,L,m))
        err={k:abs(fsum(v)-real(Q(ref['by_N'].get(k,0))))for k,v in rows0.items()}
        out[m]=dict(terms=len(T),max_error=max(err.values()),values={k:fsum(v)for k,v in rows0.items()})
        print(c,m,len(T),max(err.values()),flush=True)
        if m==32:assert max(err.values())<1e-12,err
    return out
if __name__=='__main__':
    W={c:verify(c)for c in ('FFF','FFA','FAA')}
    (results/'v20jric_audit4_num.json').write_text(json.dumps(W,indent=1)+'\n',encoding='utf8')
