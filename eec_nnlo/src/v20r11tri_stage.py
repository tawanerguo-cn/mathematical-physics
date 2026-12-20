"""Keep the three last-variable factors compact during moving-pole reduction."""
from v20rvjet_ireduce import parts,compact,addterm,sign,add
from v20rvjet_rat import Mat,Q,Series,P
from v20rvjet_apush import NQ
from v20r11tri_last import step
from v20raypush import jump
from collections import defaultdict
from functools import lru_cache
from time import perf_counter


@lru_cache(None)
def power(q,h):
    return P([1,-1])**q * P([1,-2])**h


@lru_cache(None)
def reduced(P0):
    """The coefficient of each partial fraction in u is a Laurent polynomial in t."""
    levels=defaultdict(dict)
    for (i,n,r),a in parts(1,P0).items():levels[i,n][r]=a
    D={}
    for key,C in levels.items():
        t,q,h=map(min,zip(*C.keys()))
        a=P()
        for (i,j,k),c in C.items():
            a+=(power(j-q,k-h)*c).left_shift(i-t)
        if a:D[key]=(t,q,h,a)
    return D


def partial(E,X):
    support={}
    rows=[]
    for (p,k,G),v in X.items():
        if not v.length():continue
        t,q=p[:2];a,c,d,h=p[2:]
        R=p[2:]if len(E.Z)==4 else p[2:5]
        assert len(E.Z)==4 or h==0
        V=v*sign(c+d)
        for (i,n),(x,y,z,f)in reduced(R).items():
            r=(i,n,k,G);l=t+d+x;m=q+y;u=h+z
            rows.append((r,l,m,u,f,V))
            if r not in support:support[r]=(m,u)
            else:support[r]=(min(support[r][0],m),min(support[r][1],u))
    out=defaultdict(dict)
    for r,l,m,u,f,V in rows:
        i,n,k,G=r
        a,b=support[r]
        Y=out[i,n]
        for s,c in enumerate((f*power(m-a,u-b)).coeffs()):
            if c:addterm(Y,((l+s,a,b),k,G),V*c)
    reduced.cache_clear()
    return out


def middle(E,X):
    M=E.M[1]
    d=M[0].nrows()
    W=sum(M,Mat(d,d))
    B=jump(1,NQ)
    t=perf_counter()
    T=partial(E,X)
    print('partial',sum(len(h)for h in T.values()),round(perf_counter()-t,2),flush=True)
    out={}
    while any(n!=-1 for i,n in T):
        i,n=max(T,key=lambda a:abs(a[1]+1))
        V=T.pop((i,n))
        if not V:continue
        V=compact(V,2)
        by={}
        for (p,k,G),x in V.items():
            if not x.length():continue
            if (p,G)not in by:by[p,G]=Mat(NQ,d)
            for a,c in enumerate(x.coeffs()):by[p,G][a,k]=c
        for (p,G),Y in by.items():
            L=step(Y,M[i] if n<0 else W,n+1,B)
            for j,H in enumerate(M):
                if i==j or not H:continue
                U=L*H
                if not U:continue
                R=[0]*len(M);R[i]=n+1;R[j]=-1
                Q0=[(k,Series(list(col),prec=NQ))for k,col in enumerate(zip(*U.tolist())) if any(col)]
                for (k,m,r),z in parts(1,tuple(R)).items():
                    if (k,m)==(i,n):continue
                    assert abs(m+1)<abs(n+1)
                    y=add(p,r)
                    for a,x in Q0:addterm(T[k,m],(y,a,G),x*z)
    for (i,n),Y in T.items():
        for (p,k,G),x in Y.items():
            if x.length():addterm(out,(p,k+i*d,G),x)
    out=compact(out,2)
    print('middle',len(out),round(perf_counter()-t,2),flush=True)
    return out
