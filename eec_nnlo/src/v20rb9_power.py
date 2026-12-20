"""Finish the mass, one-edge and bulk power reduction for opposite edges."""
from v20rb9_448 import *
from v20rb9_fast import outer_fast
from flint import acb_poly as AP

def groups(raw):
    top,B0,B1,E1,G0=raw
    m=max(k[2]for k in B1)
    M=defaultdict(Z);D=defaultdict(Z);G=defaultdict(Z)
    W=defaultdict(Z)
    for (p,H,n),v in B1.items():W[p,H,n]+=v*xx**(m-n)
    for n in range(m,0,-1):
        for p,H,r in list(W):
            if r!=n:continue
            v=W.pop((p,H,r))
            for i in range(n):
                M[p-2-i,H-n+i,p-2]+=v*xx**(n-1)*(-LL)**(n-1-i)*comb(n-1,i)
            w=(2*hh+p-1)*v
            W[p-1,H-1,n-1]-=w
            W[p-1,H,n-1]+=w*xx
    # A=V-x has symmetric powers satisfying A+B=S+1-2x, AB=C-xL.
    terms=defaultdict(Z)
    for (p,H,d),v in E1.items():
        if d<0:terms[p,H,-d,p]+=v
        else:D[p,H,d,p]+=v*xx**m
    for n in range(max(k[2]for k in terms),0,-1):
        for p,H,r,f in list(terms):
            if n!=r:continue
            v=terms.pop((p,H,r,f))
            w=v if r>1 else v*Q(1,2)
            terms[p,H-1,n-1,f]+=w
            terms[p,H,n-1,f]+=w*(1-2*xx)
            if r>1:
                terms[p-1,H,n-2,f]-=w
                terms[p,H,n-2,f]+=w*xx*LL
    for (p,H,r,f),v in terms.items():M[p,H,f]+=v*xx**m
    for (s,p,d,f),v in B0.items():D[p,1+s-p,d,f]+=v*xx**m*(xx*LL)**top
    for (p,H,q,j,b),v in G0.items():
        G[p,q,j,p+H-1-j-b]+=v*xx**m
    for (p,H,f),v in M.items():D[p,H,0,f]+=v
    return top,m,clean(W),clean(D),clean(G)

if __name__=='__main__':
    t=monotonic()
    tab=groups(compile448(data((448,))))
    print('elapsed',monotonic()-t,flush=True)
    for name,W in zip(('bulk','single','Gauss'),tab[2:]):
        print(name,len(W),sum(len(x)for x in W.values()),[(min(j),max(j))for j in zip(*W)],flush=True)
