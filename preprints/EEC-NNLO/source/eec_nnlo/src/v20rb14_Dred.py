"""Contract the two endpoints before raising d and the f power."""
from v20rb14_Dsource import *

def reduced(T,verbose=True):
    st=time.monotonic()
    (tag,off,j0,p0),R,V,V1,E=initial(T,verbose)
    a0=min(q[4]for q in R); b0=min(q[5]for q in R)
    top=max(a+b-a0-b0 for m,p,i,n,a,b,d in R)
    j0-=top
    V=defaultdict(zero,{q:v*l**top for q,v in V.items()})
    V1=defaultdict(zero,{q:v*l**top for q,v in V1.items()})
    E=defaultdict(zero,{q:v*l**top for q,v in E.items()})
    Z=defaultdict(zero)
    for (m,p,i,n,a,b,d),v in R.items():
        for k in range(b-b0+1):
            j=a-a0+k
            Z[m,p,i,n,j,d]+=v*((-1)**k*comb(b-b0,k))*l**(top-j)
    Z=defaultdict(zero,clean(Z))
    if verbose:print('beta',len(Z),sum(len(v)for v in Z.values()),time.monotonic()-st,flush=True)
    # v=1/(1+r); Lv g=D v-x and Lv e=D v-x f.
    for j in range(top,0,-1):
        for q in list(Z):
            if q[4]!=j:continue
            m,p,i,n,j,d=q
            v=Z.pop(q)
            Z[m,p+1,i+1,n,j-1,d]-=v*xx
            if m:
                V1[p-i,p+1,n,a0+j,b0,d,0]+=v*l**(j-1)
            else:
                for r in range(i+1):
                    E[p+1,0,n+r,a0+j,b0,d+r]+=v*comb(i,r)*l**(r+j-1)
    Z=defaultdict(zero,clean(Z))
    if verbose:print('angular',len(Z),sum(len(v)for v in Z.values()),time.monotonic()-st,flush=True)
    pm=max(q[1]for q in Z)
    for p in range(min(q[1]for q in Z),pm):
        for q in list(Z):
            if q[1]!=p:continue
            m,p,i,n,j,d=q
            v=Z.pop(q)
            Z[m,p+1,i,n,0,d]+=v
            Z[m,p+1,i,n+1,0,d]+=v
            Z[m,p+1,i,n+1,0,d+1]-=v*xx
            if m:V1[p+1-i,p+1,n+1,a0,b0,d+1,0]+=v
    Z=clean(Z)
    nmax=max(q[3]for q in Z)
    C=defaultdict(zero)
    for (m,p,i,n,j,d),v in Z.items():
        assert p==pm and j==0
        for k in range(n):
            C[m,d-n+1,i+k]+=v*comb(n-1,k)*(-1)**(n-1-k)*l**(nmax-n)
    C=clean(C)
    assert all(C.get((1-m,d,i),zero())==-v for (m,d,i),v in C.items())
    C={(d,i):v for (m,d,i),v in C.items()if m}
    V=clean(V);V1=clean(V1);E=clean(E)
    if verbose:
        print('common',a0,b0,p0,pm,nmax,off,j0,time.monotonic()-st,flush=True)
        for q in (V,V1,E,C):print(len(q),sum(len(v)for v in q.values()),[(min(z),max(z))for z in zip(*q)],flush=True)
    return (tag,off,j0,p0,pm,a0,b0,nmax),V,V1,E,C

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(243,)
    R=reduced(data_extra(ids))

