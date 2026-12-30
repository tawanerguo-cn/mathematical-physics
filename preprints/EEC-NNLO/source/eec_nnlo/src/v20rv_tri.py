"""Two-scale 1+3 triangle, exact coefficients relative to a common Gamma ratio."""
from collections import defaultdict,Counter
from functools import lru_cache
from math import prod, comb
from v20rv_table import Q,read
def triangle(b,m,a):
    i,j,k=a
    A=1-m-b
    def rise(x,n):return prod(x+r for r in range(n)) if n>=0 else 1/prod(x-r-1 for r in range(-n))
    # Gamma(A) Gamma(i+1-A) Gamma(j+k+2-A) / Gamma(i+j+k+3-2A)
    # divide by Gamma(-b)*Gamma(1+b)^2/Gamma(2+2b).
    W=rise(-b,1-m)*rise(1+b,i+m-1)*rise(1+b,j+k+m)/rise(2+2*b,i+j+k+2*m-1)
    out=defaultdict(lambda:0)
    for r in range(j+1):
        for s in range(k+1):
            v=(-1)**(r+k-s)*comb(j,r)*comb(k,s)*W/(r+s+m+b)
            out[k-s,0]+=v
            out[k+r+m,1]-=v
    return j+k+1,dict(out)
def triangles(b,T):
    @lru_cache(None)
    def expand(m,a):return triangle(b,m,a)
    out=defaultdict(lambda:0)
    for c,k,m,a,p,t,g,d,w in T:
        if k not in [(1,2),(2,1)]:continue
        if k==(1,2):a=a[2::-1];p=p[::-1];t=2-t
        else:a=a[:3]
        if t==1 or (t==2 and p[1]>p[2]):t=1-t if t<2 else 2;p=(p[0],p[2],p[1])
        L,P=expand(m,a)
        for (r,s),v in P.items():
            key=c,t,p[0]-r,p[1],p[2],s,L
            out[key]+=w*(4+2*b)**d*v
    return {key:v for key,v in out.items() if v}
if __name__=='__main__':
    z=triangles(Q(1,13),read())
    print(len(z),Counter((c,L)for c,t,F,M,N,s,L in z))
    for k,v in z.items():
        if k[0]=='FFf':print(k,str(v))

