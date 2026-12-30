"""Integer shifts of the three-state angular solution in epsilon form."""
from v20rvjet_lambda import *
@lru_cache(None)
def raise_a(slope,n):
    assert slope[0]==3 and n>=0
    if not n:return (base(0),base(1),base(2))
    Y,S,Z=raise_a(slope,n-1)
    a,p,q=(b*i for i in slope);a+=n-1
    d=a+2*b+1
    D=d*(d+p+q+1)
    W=a*a+2*a*b-a*p+a*q+2*a-2*b*p+2*b-2*p*q-p+q+1
    y=mix(shift(Y,c=d*(a+b+p+1)),shift(Y,U,q*(d+2*p)),shift(S,V,a*(d+2*p)),shift(Z,U,-p*(d+2*q)))
    w=mix(shift(Y,U,q*(d+p)),shift(S,V,a*(d+p)),shift(Z,U,-p*q))
    z=mix(shift(Y,c=(b+p)*d),shift(Y,U,2*q*(b+p)),shift(S,V,2*a*(b+p)),shift(Z,U,W))
    return tuple(shift(m,c=1/D)for m in (y,w,z))
@lru_cache(None)
def raise_p(slope,i,j):
    if not j:
        if slope[0]==3:
            Y,S,Z=raise_a(slope,i)
            a,p,q=(b*n for n in slope);a+=i
            W=mix(shift(Y,c=1-p/a),shift(S,c=-1),shift(Z,c=p/a))
            return Y,S,W
        assert i==0
        return base(0),base(1),base(2)
    Y,S,X=raise_p(slope,i,j-1)
    a,p,q=(b*n for n in slope);a+=i;p+=j-1
    D=a+2*b+p+q+2
    y=mix(shift(Y,c=a+b+p+1),shift(S,c=-a),shift(X,U,-a))
    w=mix(shift(S,c=a+2*b+p+1),shift(X,U,-q))
    z=mix(shift(Y,c=a+b),shift(S,c=-2*(a+b)),shift(X,U,1-a+p+q))
    return tuple(shift(m,c=1/D)for m in (y,w,z))
@lru_cache(None)
def yshift(slope,i,j,k):
    a,p,q=(b*n for n in slope)
    K=a+2*b+p+q+1
    if k>=1:
        return mix(*(shift(yshift(slope,i,j+t,0),c=sign(t)*comb(k,t))for t in range(k+1)))
    if k==-1:
        assert j>=0 and slope[0]==3
        Y,S,Z=raise_a(slope,i)
        M=mix(shift(Y,c=(K+i)/(b+q)),shift(S,c=-(a+i)*(K+i)/(q*(b+q))))
        return mix(M,*(shift(yshift(slope,i,t,0),c=-1)for t in range(j)))
    assert k==0
    if j<0:
        assert j==-1 and slope[0]==3
        return shift(raise_a(slope,i)[2],c=(K+i)/(b+p))
    if i==-1:
        return shift(raise_p(slope,0,j)[2],c=(K+j)/(a+b))
    if i==1 and slope[0]==0:
        Y=raise_p(slope,0,j)[0]
        ratio=(1+b+p+j)/(2+2*b+p+q+j)
        return mix(shift(Y,U,1-2*ratio),shift(Y,c=ratio))
    return raise_p(slope,i,j)[0]
def three(slope,i,j,k):
    return shift(yshift(slope,i,j,k),c=1/(1+(2+sum(slope))*b))

