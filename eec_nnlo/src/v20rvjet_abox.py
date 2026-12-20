"""One-mass box reduced to the three endpoints 1, P=1-t and B=tz."""
from v20rvjet_aan import *
E1=(0,0,0,0,0);Et=(1,0,0,0,0);Ep=(0,1,0,0,0)
Ez=(0,0,1,0,0);Eq=(0,0,0,1,0);Er=(0,0,0,0,1)
Lp=(0,1,1,-1,0)
Bv=(1,0,1,0,0)
endpoints=[E1,Ep,Bv]
sum_l=[(0,0,0,-1,1),(0,1,0,-1,0),(0,0,1,-1,1)]
@lru_cache(None)
def primitive(i,m,n):
    z=endpoints[i]
    if n==0:return shift(base(i),times(z,m+1),1/(b+m+1))
    if m>=1:return mix(primitive(i,m-1,n-1),shift(primitive(i,m-1,n),Lp,-1))
    if m==-1:return shift(mix(primitive(i,-1,n-1),shift(primitive(i,0,n),c=-1)),times(Lp,-1))
    assert m==0
    if n==1:return shift(base(i+3),c=1/b)
    return shift(mix(shift(base(i),add(z,times(sum_l[i],1-n))),shift(primitive(i,0,n-1),c=n-2-b)),times(Lp,-1),Q(1,n-1))
@lru_cache(None)
def box_atom(A,nu):
    a,c,d,e=nu
    n=a+c+1
    ans={}
    for i in range(a+1):
        for j in range(c+1):
            h=i+j+1-A
            C=sign(a-i+j)*comb(a,i)*comb(c,j)/(b+h)
            for l in range(d+1):
                k=e+a-i
                for r in range(k+1):
                    m=c-j+h+l+r
                    w=C*comb(d,l)*comb(k,r)*sign(l+k-r)
                    delta=(-1-d-e,k-r,a-i,-n,0)
                    ans=mix(ans,shift(mix(primitive(0,m,n),shift(primitive(1,m,n),c=-1)),delta,w))
            for l in range(d+1):
                for r in range(c-j+1):
                    m=e+a-i+h+l+r
                    w=-C*comb(d,l)*comb(c-j,r)*sign(l)
                    delta=(-1-e-l,c-j-r,-1-e-l-r+n,-n,0)
                    ans=mix(ans,shift(primitive(2,m,n),delta,w))
    return ans
def cut_atom(A,nu):
    a,c,d,e=nu
    g,G=gamma(((A,-1),(2+a+c-A,1),(2+d+e-A,1)),((4+sum(nu)-2*A,2),))
    return g,G,box_atom(A,tuple(nu))
