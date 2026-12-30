"""Survey positive-domain elimination orders for the central two-gap kernels."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backgap12_gauss import families,H,tag
from v20jetr import ring,getset,order,reduce1,fkey,factors_key,split,deg,pp
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations

def compatible(h,rows):
    dim=len(h.fs)+1
    O=ring()
    def to(p):return O.from_dict({tuple(map(int,m[:-1]))+(0,)*(12-dim):int(c)for m,c in p.terms()})
    P=[to(h.U),to(h.V)];B=list(map(to,h.B))
    if not all(P):return
    Q=Counter(tuple(i for i,j in enumerate(t[7:14])if j<0 and i not in (0,1,3))for c,t,y in rows)
    for key,n in Q.items():
        S=getset(P+[B[i]for i in key])
        T=all_orders(S,tuple(range(dim)))
        yield key,n,T

@lru_cache(4096)
def all_orders(S,indices):
    if not indices:return [()]
    if any(c<=0 for p in S for m,c in p):return []
    out=[]
    for j in indices:
        V=reduce1(S,j)
        if V is not None and len(V)<20:
            for t in all_orders(V,tuple(i for i in indices if i!=j)):out.append((j,*t))
    return out

def audit(k):
    for f,rows in sorted(families(k).items(),key=lambda x:(len(x[0]),x[0])):
        if len(f)<3:continue
        base=H(f);out=list(compatible(base,rows))
        if not out:continue
        print(tag(f),sum(n for key,n,T in out if T),sum(n for key,n,T in out),
            tuple((key,T[0]if T else '-')for key,n,T in out),flush=True)
if __name__=='__main__':audit(2)
