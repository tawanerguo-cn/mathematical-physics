"""Projects k=ell=0 onto positive rays. The first three coordinates are
odds variables f/(1-f), t/(1-t), P/(1-P), the rest a loop projective chart.
"""
from v20stage import Stage,MZV,Mat,Q,deg,fkey,pp,ring,facts,flags,split,reduce1
from v20rmv import lanes
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from math import prod
def flip(mask,v):
    s=mask
    for j,k in ((0,1),(2,2)):
        if v&k and (mask>>j)&3 in (1,2):s^=3<<j
    return s
def canonical(N,E):
    e=tuple(sorted(set(E)&{13,14}))
    def options():
        for rev in range(2):
            M=tuple(q^N[-1] for q in reversed(N))if rev else N
            for s in range(4):
                yield tuple(flip(m,s)for m in M),tuple(sorted(flip(m,s)for m in e)),rev,s
    return min(options())
@lru_cache(None)
def groups():
    T=defaultdict(list)
    for g,i,k,j,E,N,I,sw,w,l in lanes():
        if k or j:continue
        M,e,rev,s=canonical(N,E)
        T[M,e].append((g,rev,s,l))
    return dict(sorted(T.items(),key=lambda q:(len(q[0][0]),q[0])))
@lru_cache(None)
def setup(N,E,pivot=0):
    g=ring().gens()
    chart,pivot=divmod(pivot,len(N))
    inv,chart=divmod(chart,3)
    f,t,p=g[:3];a=iter(g[3:]);one=ring().constant(1)
    alpha=[one if j==pivot else next(a)for j in range(len(N))]
    A,B,C=1+f,1+t,1+p
    den=A*B*C
    x,y,m=((p*f,p,A),(A,p,p*f),(p,A,p*f))[chart]
    mass={3:0*one,5:x*t,9:x,6:y*t,10:y,7:(x+y)*t,11:x+y,12:m*B,13:B*(m+x),14:B*(m+y),15:den}
    F=sum(alpha[i]*alpha[j]*mass.get(m^n,0*one)for (i,m),(j,n)in combinations(enumerate(N),2))
    H=sum(alpha)
    # Powers x,y,m,t,c,P,1-x,1-y then loop variables, H, F0.
    def v(u):return [(u,1),(A,-1),(C,-1)]
    mon=[v(x),v(y),v(m),[(t,1),(B,-1)],[(B,-1)],v(x+y),v(y+m),v(x+m)]
    mon+=[[(u,1)] for u in alpha]+[[(H,1)],[(F,1),(den,-1)]]
    J=[(A,-2),(B,-2),(C,-2),(p,1),(C,-1)]
    if inv:
        def invert(L):
            for W,n in L:
                d=tuple(int(x)if (inv>>i)&1 else 0 for i,x in enumerate(W.degrees()))
                if any(d):
                    def reflect(t):
                        return tuple(k-int(x)if k else int(x)for k,x in zip(d,t))
                    W=ring().from_dict({reflect(t):q for t,q in W.terms()})
                    for x,k in zip(g,d):
                        if k:yield x,-n*k
                if not W.is_constant():yield W,n
        mon=[list(invert(L))for L in mon]
        J=list(invert(J))+[(g[i],-2)for i in range(len(N)+2) if inv>>i&1]
    slopes=[2,2,1,1,1,0,0,0]+[0]*len(N)+[-2,1]
    D=Counter()
    for i,(L,s)in enumerate(zip(mon,slopes)):
        if i==6 and 14 not in E or i==7 and 13 not in E:continue
        for poly,n in L:
            for h,w in facts(poly):D[h]+=w*s*n
    D={k:Mat([[v]])for k,v in D.items()}
    return D,mon,J
def pos(K):
    return all(c>0 for f in K for _,c in f)
@lru_cache(20000)
def order(K,avail,strict=True,mixed=False):
    if not avail:return ((),())if not K else None
    opt=[]
    for j in avail:
        R=reduce1(K,j)
        if R is None or strict and len(avail)>2 and not pos(R):continue
        rows=tuple(split(k,j)for k in K if deg(k)[j])
        if len(rows)>6:continue
        out=order(R,tuple(i for i in avail if j!=i),strict,mixed)
        if out is None:continue
        rest,cost=out
        values={c for L in flags(rows,rest)for i,c in L}
        if len(avail)==1:
            if values not in ({1},{1,2},{1,-1},{1,Q(1,2)})and not(mixed and values=={1,2,-1}):continue
        elif values!={1}:continue
        weights=(len(rows),)+cost
        path=(j,)+rest
        opt.append(((prod(weights),sum(prod(weights[:i+1]) for i in range(len(weights))),weights,tuple(i<3 for i in path)),path,weights))
    return min(opt)[1:] if opt else None
@lru_cache(None)
def best(N,E):
    opt=[]
    for piv in range(len(N)*3):
        if piv==len(N) and opt:break
        D,_,_=setup(N,E,piv)
        K=frozenset(k for k in D if len(k)>1)
        O=order(K,tuple(range(len(N)+2)))
        if not O:continue
        path,cost=O
        opt.append((prod(cost),cost,piv,path))
    if not opt:
        for piv in range(len(N)):
            D,_,_=setup(N,E,piv)
            K=frozenset(k for k in D if len(k)>1)
            O=order(K,tuple(range(len(N)+2)),False,True)
            if O:
                path,cost=O
                opt.append((prod(cost),cost,piv,path))
    if not opt:
        out=orientation(N,E)
        if out:opt.append(out)
    return min(opt) if opt else None

def orientation(N,E):
    """Linear factors with a positive leading root scale at every intermediate step."""
    from v20r00_paths import tops
    allp=[]
    for p in range(len(N)):
        D,_,_=setup(N,E,p)
        K=frozenset(k for k in D if len(k)>1)
        for path,cost,sig in tops(K,tuple(range(len(N)+2))):
            allp.append((prod(cost),cost,p,path,K))
    for size,cost,p,path,K in sorted(allp):
        options=list(range(1<<(len(N)+2)))
        for k,j in enumerate(path):
            rest=path[k+1:]
            items=[split(f,j)for f in K if deg(f)[j]]
            valid={}
            for inv in options:
                sub=inv & (sum(1<<i for i in rest))
                if sub in valid:continue
                def lc(q):
                    return min((tuple((-1 if (inv>>i)&1 else 1)*int(e[i])for i in rest),int(r)) for e,r in q.terms())[1]
                values={Q(lc(v),lc(u))for u,v in items}
                valid[sub]=values=={1}or not rest and values in ({1,2},{1,-1},{1,Q(1,2)},{1,2,-1})
            options=[v for v in options if valid[v&sum(1<<i for i in rest)]]
            if not options:break
            K=reduce1(K,j)
        if options:return size,cost,p+len(N)*3*min(options),path
if __name__=='__main__':
    for i,((N,E),G) in enumerate(groups().items()):
        v=best(N,E)
        print(i,N,E,len(G),v,flush=True)
    print('solved',sum(len(v)for k,v in groups().items()if best(*k)),order.cache_info())
