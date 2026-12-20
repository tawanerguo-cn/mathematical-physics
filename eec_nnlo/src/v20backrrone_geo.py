"""Search endpoint-preserving changes of the two positive scales."""
from v20backrrone_stage import *
from v20jetr import reduce1,split,deg,pp
from v20connection import flags
from v20backgap12_mirror import inputs
from functools import cache
def sub(u,v):return tuple(i-j for i,j in zip(u,v))
def times(u,n):return tuple(i*n for i in u)
def addv(u,v):return tuple(i+j for i,j in zip(u,v))
def tangent(plan):
    # elementary matrices in the logarithms of x,y,l1,l2,1+y
    v,e=plan
    w=((0,0,0),(1,0,0),(0,1,0))if v[0]==0 else ((0,0,0),(1,0,-1),(1,1,-1))
    h=[w[i]for i in v[1:]]
    M=[sub(j,h[0])for j in h[1:]]
    U=((0,0),(1,0),(0,1))
    t=[U[i]for i in e]
    return tuple((x,y,0,0,z)for x,y,z in M)+tuple((0,0,*sub(j,t[0]),0)for j in t[1:])

def baseplans():
    for i in (0,1):
        for v in permutations(range(3)):
            for j in range(3):
                yield (i,*v),(j,*(w for w in range(3)if w!=j))

@lru_cache(4096)
def mapped(P,M):
    W=ring();X=W.gens();B=X[:4]+(1+X[1],)
    H=[]
    for k,w in P:
        h=tuple(sum(v*z for v,z in zip(k[:4],col))for col in zip(*M))
        H.append((h,w))
    d=tuple(map(min,zip(*(h for h,w in H))))
    p=sum(w*prod((t**j for t,j in zip(B,sub(h,d))if j),start=W.constant(1))for h,w in H)
    return p,d

def combinationsS(h,M):
    return tuple(mapped(fkey(unpack(h,t)),M)for t in (h.U,h.V,*h.B))

@lru_cache(8192)
def paths(S,idx):
    if not idx:return ((0,()),)
    if any(c<=0 for f in S for h,c in f):return ()
    out=[]
    for j in idx:
        if idx[-1]>=2 and j<2:continue
        R=reduce1(S,j)
        if R is None or len(R)>=12:continue
        active=[split(k,j)for k in S if deg(k)[j]]
        rest=tuple(i for i in idx if i!=j)
        for n,h in paths(R,rest):
            T=flags(active,h)
            if all(t==1 for block in T for i,t in block):
                out.append((n+len(active)**2,(j,*h)))
    return tuple(out)
def possible(h,ids,plans=baseplans):
    x,y=ring().gens()[:2]
    out=[]
    for plan in plans():
        M=tangent(plan)
        W=combinationsS(h,M)
        S=getset([W[j][0]for j in (0,1,*(k+2 for k in ids))]+[1+y])
        valid=paths(S,(0,1,2,3))
        if valid:
            n,t=min(valid)
            out.append((n,plan,t))
    return sorted(out)
def show(k):
    for name,fs,rows in inputs(k):
        if len(fs)!=3:continue
        h=H(fs)
        ids=set(tuple(i for i,l in enumerate(t[7:14])if l<0 and i in (2,4,5,6))for c,t,q in rows)
        T=possible(h,tuple(sorted(set().union(*ids))))
        print(name,(T[0] if T else [(a,(possible(h,a)or['-'])[0])for a in sorted(ids)]),flush=True)
if __name__=='__main__':show(int(sys.argv[1]))
