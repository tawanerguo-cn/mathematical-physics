"""Same-component 2+3 raw EEC; unmeasured pair collapsed analytically."""
from collections import defaultdict
from itertools import combinations
from functools import lru_cache
from math import prod
from flint import arb
from v20rv_fuchs import C, ctx, B, gauss, half
from v20input import colors, getlines, Q, results
from v18split import components

edges=list(combinations(range(5),2))
def read():
    out={}
    for e,T in getlines('RR'):
        parts=components(e)
        if len(parts)!=2 or len(parts[0])!=2:continue
        if not any(0 in a and 1 in a for a in parts):continue
        out[tuple(e)]=T
    assert len(out)==6
    return out

def powers(e,S):
    for l,(a,b) in enumerate(edges):
        if a in S and b in S:yield l,e.count(1<<a|1<<b)

def mult(h,n):
    if n>=0:return prod(h+i for i in range(n))
    return 1/prod(h-i for i in range(1,1-n))

def rows(e,T,b):
    h=1+b;A,B3=components(e)
    P=defaultdict(lambda:defaultdict(lambda:C(0)))
    for c,k,w,a,d in T:
        m=tuple(map(int,w))
        xs=[(i,j) if i in A else (j,i) for l,(i,j) in enumerate(edges)
            if (i in A)!=(j in A) for _ in range(m[l])]
        [(i,j)]=xs
        [(la,da)]=powers(e,A)
        assert m[la]-da==-1
        v=Q(a,2*d)*b**k
        E={edges[l]:m[l]-u for l,u in powers(e,B3)}
        assert sum(E.values())==0
        if 0 in A:
            # <p_j> = <x_j>/2 P_B
            factor=prod(mult(h,x) for x in E.values())*sum(h+x for edge,x in E.items() if j in edge)/(3*h)
            key=()
            v*=factor
        else:
            assert A==(3,4) and e.count(7)==2
            F,M,N=[-E[u] for u in [(0,1),(0,2),(1,2)]]
            if j==1 or (j==2 and N<M):M,N=N,M
            key=F,M,N,j==2
        P[key][colors[c]]+=v
    return P

def masters(h,T):
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (f,m,n,third),D in T.items():
        g=2
        def add(w,j,l,a,d,e,dm=0,dn=0,dg=0):
            if not w:return
            u,v=sorted((m+dm,n+dn))
            for c,x in D.items():out[f,u,v,g+dg,j,l,a,d,e][c]+=w*x
        if third:
            add(h,0,0,0,0,0)
            add(h-1,0,0,0,1,0)
            add(-g*(g+1),1,1,0,1,1,dg=2)
            add(-g*m,1,1,0,1,1,dm=1,dg=1)
            add(-g*n,1,1,0,1,1,dn=1,dg=1)
            add(-m*n,1,1,0,1,1,dm=1,dn=1)
        else:
            add(1,1,0,1,0,1)
            add(g,1,0,1,1,1,dg=1)
            add(n,1,0,1,1,1,dn=1)
    return {s:D for s,D in out.items() if any(D.values())}

def angular(h,N):
    eta=2*h+1
    @lru_cache(None)
    def V(f,m,n,g,j):
        k=eta+j-f
        d=m+n+g
        fac=(k-m).gamma()*(k-n).gamma()*k.rgamma()*C(g).rgamma()
        F=gauss(m,k-n,k).wt(0,m-k)
        return fac,F.euler(2*k-d,g,N),k,d
    @lru_cache(None)
    def R(f,m,n,g,j,r,e):
        fac,T,k,d=V(f,m,n,g,j)
        L=h-d+r+k; H=2*h-1+e
        w=T.flip().wt(0,k-L-H).euler(L,H,N)
        return fac,w.flip(),L-k-f
    @lru_cache(None)
    def evolve(f,m,n,g,j,l,a,r,e):
        fac,F,t=R(f,m,n,g,j,r,e)
        power=t+l
        # removable resonance in a nonphysical solution of the enlarged system
        Y=F.wt(0,a).euler(eta+power+half**(4*N//5),4*h-1,N)
        return fac,Y,power
    return evolve

def value(h,T,angles,N,fn):
    b=h-1
    pref=(-3*arb.const_euler()*b).exp()/(2*h)
    if () in T:
        assert len(T)==1
        w=(h.gamma()*(2*h).rgamma())**3 * B(2*h,h)/B(h,h) * B(2*h,4*h-1)*B(2*h+1,2*h-2)
        Y=gauss(2*h,2*h,6*h-1)
        allterms=[(pref*w,Y,-1,T[()])]
    else:
        pref*=B(h,h)/(b*h.gamma()*(4*h-1).gamma())
        allterms=[(pref*w,Y,q,D) for key,D in masters(h,T).items() for w,Y,q in [fn(*key)]]
    out={s:defaultdict(lambda:C(0))for s in angles}
    for w,Y,q,D in allterms:
        if not Y.v[0,0].is_finite():raise ArithmeticError(q)
        if 'C_parameter' in angles:
            v=6*w*Y.beta(h+1+q,h+1,N+30)
            for c,u in D.items():out['C_parameter'][c]+=u*v
        for s,y in Y.values([s for s in angles if s!='C_parameter'],N).items():
            z=C(s)
            v=w*y*z**q*(z*(1-z))**b
            for c,u in D.items():out[s][c]+=u*v
    return out

def raw(b,T,angles,N):
    h=1+b; fn=angular(h,N)
    return {e:value(h,rows(e,U,b),angles,N,fn) for e,U in T.items()}

if __name__=='__main__':
    import time
    ctx.prec=245
    T=read();t0=time.time()
    for N in [36,74]:
        R=raw(C('.023'),T,['.5'],N)
        for e,S in R.items():print(N,e,{k:v.str(12)for k,v in S['.5'].items()},flush=True)
        print(time.time()-t0,flush=True)
