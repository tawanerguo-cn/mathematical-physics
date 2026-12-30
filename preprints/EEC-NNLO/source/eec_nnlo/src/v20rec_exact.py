"""Exact h-rational coefficients of the projected recoil kernel."""
from collections import Counter,defaultdict
from functools import lru_cache
from math import prod,comb
import json
from v20input import Q, Poly, results
from v20rec import read,compile_rows,groups

def rf(i,n):
    return Counter({(i,j):1 for j in range(n)}) if n>=0 else Counter({(i,j):-1 for j in range(n,0)})
def beta(i,j,p,q):
    z=rf(i,p)
    z.update(rf(j,q))
    z.subtract(rf(i+j,p+q))
    return z
def canonical(T):
    out=Counter()
    for (i,j),n in T.items():
        out[Q(j,i)]+=n
    return out,prod((Q(i)**n for (i,j),n in T.items()),start=Q(1))
def factor(T,f):
    norm=Counter({(1,-1):f})
    i,j,k,p,q,t,r=T
    norm.update(beta(1,1,p,q))
    norm.update(beta(2,1,i,j))
    norm.update(beta(1,1,k,0))
    norm.subtract(rf(1,t))
    norm.subtract(rf(1,r))
    return canonical(norm)
@lru_cache(None)
def product(terms):
    return prod((Poly([1+t,1])**n for t,n in terms),start=Poly([1]))
def poly(V):
    return product(tuple(sorted((t,n)for t,n in V.items()if n)))
def clear(terms):
    # same denominator for entire family, b = h-1
    den=Counter()
    for _,norm,_ in terms:
        for t,n in norm.items():den[t]=max(den[t],-n)
    out=defaultdict(lambda:Poly([]))
    for ix,norm,w in terms:
        dd=den.copy()
        dd.update(norm)
        out[ix]+=poly(dd)*w
    return poly(den),{k:v for k,v in out.items() if v}
def exact(T):
    @lru_cache(None)
    def fact(v,f):
        return factor(v,f)
    ts=[]
    for i,c,key,f,q in T:
        g,a,d,m,cy,cx,flag,w,j,k,*tail=key
        norm,coef=fact((w,j,k,*tail),f)
        ts.append(((i,c,g,a,d,m,cy,cx,(w,j,k)if flag else ()),norm,q*coef))
    return clear(ts)
def value(P,x):
    y=0
    for v in reversed(P.coeffs()):y=y*x+v
    return y
def numeric(T,b):
    den,P=T
    d=value(den,b)
    out=defaultdict(dict)
    for (i,c,g,a,f,m,cy,cx,atom),v in P.items():
        out[g,a,f,m,cy,cx,atom][i,c]=value(v,b)/d
    return out
def save(name,T):
    d,P=T
    packed={'denominator':list(map(str,d.coeffs())),'rows':[[*k,list(map(str,p.coeffs()))]for k,p in sorted(P.items())]}
    (results/f'v20rec_{name}_exact.json').write_text(json.dumps(packed,separators=(',',':'))+'\n',encoding='utf-8')
def load(name):
    T=json.loads((results/f'v20rec_{name}_exact.json').read_text(encoding='utf-8'))
    return Poly(list(map(Q,T['denominator']))),{(*k,tuple(u)):Poly(list(map(Q,p)))for *k,u,p in T['rows']}
def build():
    from time import perf_counter
    import sys
    from v20rec import coeffs
    names=sys.argv[1:] or [n for n in groups if n not in ('joint','two')]
    allT=read(sum((groups[name] for name in names),()))
    for name in names:
        s=perf_counter()
        rows=compile_rows({i:allT[i] for i in groups[name]})
        T=exact(rows)
        save(name,T)
        T=load(name)
        H=coeffs(rows,Q(7,13))
        assert H==numeric(T,Q(7,13))
        print(name,'projected',len(rows),'powers',len(H),'coeffs',len(T[1]),'den',T[0].degree(),'time',perf_counter()-s,flush=True)
if __name__=='__main__':build()
