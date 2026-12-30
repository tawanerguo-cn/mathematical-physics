"""Poles and lower powers in coordinates u=1-R and v=1-S."""
from v20rb7_skew import *

def drop_uv(h,keys,low):
    zero=lambda:Mat(len(keys),1)
    bk=lambda:defaultdict(lambda:defaultdict(zero))
    buckets=bk();bulk=bk()
    pol=defaultdict(zero)
    res=defaultdict(zero)
    eta=2*h+1
    for ((p,v,u,d,m,n,I,J),k,l,a,s),z in low.items():
        assert I==0 or J==0
        if J>0 or (not I and m<n):u,d,m,n,I=d,u,n,m,J
        buckets[I][(p,v,u,d,m,n),k,l,a,s]+=z
    low.clear()
    for I in range(max(buckets),-1,-1):
        for ((p,v,u,d,m,n),k,l,a,s),z in buckets.pop(I).items():
            if all(w.contains(0)for w in z.entries()):continue
            if I>=2:
                w=z/(I-1)
                if not m:res[('U',p,v,d,u,n),k,l+1-I,a,s]+=w
                for p0,u0,c in ((p,u,h+u-m-1+eta+p+I-1),(p,u+1,-(6*h+u+d+v)),(p+1,u,-eta-p)):
                    buckets[I-1][(p0,v,u0,d,m,n),k,l,a,s]+=w*c
                if m:buckets[I-1][(p,v,u,d,m-1,n),k,l,a,s]+=w*m
            elif I==0:
                bulk[m+n][(p,v,u,d,m,n),k,l,a,s]+=z
            else:
                for j in range(m):
                    bulk[m+n-1-j][(p,v,u,d,m-1-j,n),k-1-j,l+j,a,s]+=z*(-1)**j
                y=z*(-1)**m
                k-=m;l+=m
                # K=v+(1-v)D_R; replace v^n by K^n on the simple pole.
                pol[(p-n,v,u,d),k,l,a,s]+=y
                for j in range(n):
                    bulk[n-j-1][(p-j,v,u,d,0,n-j-1),k,l,a,s]-=y
                    bulk[n-j][(p-j,v,u,d,0,n-j),k,l,a,s]+=y
    for total in range(max(bulk),-1,-1):
        for ((p,v,u,d,m,n),k,l,a,s),z in bulk.pop(total).items():
            if all(w.contains(0)for w in z.entries()):continue
            if not total:
                res[('B',p,v,max(u,d),min(u,d),0,0),k,l,a,s]+=z
                continue
            if m<n:m,n,u,d=n,m,d,u
            w=z/(eta+p-1)
            bulk[total-1][(p,v,u,d,m-1,n),k,l,a,s]+=z
            bulk[total-1][(p-1,v-1,u,d+1,m-1,n),k-1,l,a,s]+=w*(4*h+v)
            if n:
                bulk[total-2][(p-1,v,u,d,m-1,n-1),k-1,l,a,s]-=w*n
            else:
                res[('U',p-1,v,u,d,m-1),k-1,l,a,s]-=w
    return res,pol

@lru_cache(None)
def monomials(g,b,c):
    ring=Ring.get(tuple('UVW'))
    u,v,r=ring.gens()
    poly=(1+r*(u+v-u*v))**g*(1+r*u)**b*(1+r*v)**c
    return [(tuple(map(int,k)),w)for k,w in poly.terms()]

def skew_reduce(h,table,debug=False):
    eta=2*h+1
    keys=sorted({(i,c)for row in table.values()for i,c,b in row})
    zero=lambda:Mat(len(keys),1)
    start=time.monotonic()
    def show(*args):
        if debug:print(*args,time.monotonic()-start,flush=True)
    hyper=Gauss(eta)
    powb=[(h-1)**j for j in range(6)]
    src=defaultdict(zero)
    @lru_cache(None)
    def gamma(p,i,j,hp,l,t):return mult(eta,p-i)*mult(eta+p,-j)*h**hp*mult(h+l,t-l)
    for (spec,(x,a,s,r),meta),row in table.items():
        p,v,u,d,m,n,i,j=spec
        c=gamma(p,i,j,*meta)
        if i<j:spec=p,v,d,u,n,m,j,i
        z=src[spec,x,a,s,r]
        for (idx,col,b),w in row.items():z[keys.index((idx,col)),0]+=w*c*powb[b]
    show('rows',len(src))
    pure=defaultdict(zero)
    low=defaultdict(zero)
    for ((p,v,u,d,m,n,i,j),x,a,s,r),z in src.items():
        for (hard,k),coeff in hyper(p,i,j).items():
            val=z*coeff
            if hard:
                g=i+j-2-k;b=k+1-i;c=k+1-j
                assert min(g,b,c)>=0
            else:
                g=0;b=k-i;c=k-j
                assert b>=0 or c>=0
            for (m0,n0,t),factor in monomials(g,max(0,b),max(0,c)):
                N=n+n0;M=m+m0
                for b0 in range(r+1):
                    y=val*(factor*(-1)**b0)
                    if hard:
                        sig=(p,v,u,d,M,N)if M>=N else (p,v,d,u,N,M)
                        pure[sig,x+t,-t,a+b0,s]+=y
                    else:
                        q=(p+k-i-j,v,u,d,M,N,max(0,-b),max(0,-c))
                        low[q,x+t,-k+max(0,b)+max(0,c)-t,a+b0,s]+=y
    del src
    show('split',len(pure),len(low))
    for ((p,v,u,d,m,n),x,l,a,s),z in pure.items():
        if all(t.contains(0)for t in z.entries()):continue
        k=v+3-2*p+m+n
        assert k<=0
        y=z*(eta+p-1)
        for t in range(-k+1):
            y=y/(4*h+v+1+t)
            for A,D,M,N in ((u,d,m,n),(d,u,n,m)):
                low[(p-1,v+t+1,A,D,M,N,1,0),x,l,a,s]+=y
            if t<-k:y=y*(k+t)
    del pure
    show('low terms',len(low))
    res,pol=drop_uv(h,keys,low)
    show('low split',len(res),len(pol))
    p0=max(t[0][0]for t in pol)
    v0=min(t[0][1]for t in pol)
    d0=min(t[0][3]+t[0][0]-p0 for t in pol)
    u0=min(d0-1,-6,min(t[0][2]for t in pol),min(t[3]-t[-1]for t,*_ in res if t[0]=='U'))
    seed=canonical(h,pol,res,(p0,v0,u0,d0))
    show('canonical',seed,len(res))
    return keys,res,seed

if __name__=='__main__':
    ctx.prec=245
    h=C('1.043').mid()
    t=time.monotonic()
    T=compile329(inputs((329,)))
    print('table',len(T),time.monotonic()-t,flush=True)
    skew_reduce(h,T,True)


