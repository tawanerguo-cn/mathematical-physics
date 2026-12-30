"""w and azimuth elimination for the one-mass A3 pole.

No angular Gram insertions are used. Both z and 1-z can have negative
integer powers, even when their b-slopes vanish.
"""
from functools import lru_cache
from math import comb
import sympy as s
from v20rvjet_rat import b,mat
from v20rvjet_lambda import add,sign
from v20rvjet_ireduce import IEuler,compact
from v20rvjet_acond import im,gamma_series
from v20rvjet_iweight import qm,ix,plus,mm
from v20rvjet_period import push

@lru_cache(None)
def connection(slopes):
    """dlog letters w,1-w,u,1-u,u-w,1-u-w."""
    a,c,A,C=slopes
    out=[]
    for k in range(6):
        w,W,u,U,h,f=[s.S.Half*int(i==k) for i in range(6)]
        p=w-W;v=u-U;Q=w+W+u+U;r=w+W-u-U
        out.append(s.Matrix([[(a+c)*Q,-a*(p-v),-c*(p+v)],
           [(2+a+c)*(p-v),-(a+2)*Q+4*(1+a)*h,-c*r],
           [(2+a+c)*(p+v),-a*r,-(c+2)*Q+4*(1+c)*f]]))
    return out

@lru_cache(None)
def integrate_w(slopes):
    a,c,A,C=slopes
    L,R0,G,H,J,K=connection(slopes)
    I=s.eye(3)
    M=(L+I*A,R0+I*C,J,K)
    X=[s.eye(6)[:3,:],s.eye(6)[3:,:],s.zeros(3,6),s.zeros(3,6)]
    total=-M[0]*X[0]-M[1]*X[1]
    for i in (1,2):X[i+1][i,:]=total[i,:]/M[i+1][i,i]
    # The first component of the IBP relation constrains W0 and W1 themselves.
    # The moving roots are u,1-u. Their mutual difference never occurs
    # in the two independent rows at the fixed roots w=0 and w=1.
    def pair(j):
        base=(G,H)[j]
        Y=[]
        for i in (0,1):
            l=2+(i^j)
            Y.append(base*X[i]+M[l]*(X[i]-X[l]))
        return s.Matrix.vstack(*Y)
    return M,X,(pair(0),pair(1))

class W(IEuler):
    """Only w is reduced here. The other two integrations use the plain basis."""
    def __init__(self,slopes):
        self.j=slopes
        M,X,F=integrate_w(slopes)
        self.M=[tuple(map(mat,M))]
        self.Y=X

@lru_cache(None)
def w0(slopes):
    a,c,A,C=slopes
    H0=gamma_series(((0,A+a),(1,C+c)),((1,A+a+C+c),))
    H1=gamma_series(((1,A+a),(0,C+c)),((1,A+a+C+c),))
    D0=im(A,0,a,0)
    D1=im(C,0,c,0)
    Y=[i-j for i,j in zip(im(A,0,a,-1),im(A,1,a,-1))]
    Z=[i-j for i,j in zip(im(C,0,c,-1),im(C,1,c,-1))]
    return [s.Matrix([h+i,-h+y,h+i,-k-j,k+j,-k+z]).applyfunc(s.expand)
            for h,k,i,j,y,z in zip(H0,H1,D0,D1,Y,Z)]

@lru_cache(None)
def system(slopes,ep):
    _,_,F=integrate_w(slopes)
    m,n,h,l,d=ep
    I=s.eye(6)
    U=(F[0]+I*h,F[1]+I*l,I*d)
    T=push(U,(s.diag(I*m,I*m),s.diag(I*n,I*n)))
    return U,T,w0(slopes)

@lru_cache(None)
def single(a0,c0,f):
    """Azimuth moments J(z^f) via the first Pearson identity."""
    a=a0*b;c=c0*b
    Y=qm(ix(1),i=-1)
    Z=qm(ix(2),j=-1)
    if f==-1:return Y
    if f==0:return ix(0)
    if f==-2:
        # n=-1 in the positive recurrence and
        # z^-1 (1-z)^-1 = z^-1 + (1-z)^-1.
        G=plus(mm(Y,-1+2*b+2*a+2*c),qm(Y,-c),
               qm(plus(Y,Z),c,j=2),qm(ix(0),-2*b-a-c))
        return qm(G,1/(a-1),i=-2)
    assert f>0
    n=f-1
    X=single(a0,c0,n)
    R0=plus(mm(X,1+2*b+2*a+2*n+2*c),qm(X,-c),
            qm(single(a0,c0,n-1),-a-n,i=2))
    P=qm(ix(2),j=1)
    for k in range(n):
        P=plus(P,qm(single(a0,c0,k),-1,j=2))
    return qm(plus(R0,qm(P,c)),1/(1+2*b+a+n+c))

@lru_cache(None)
def angular(a,c,f,q):
    if f<0 and q<0:
        return plus(angular(a,c,f+1,q),angular(a,c,f,q+1))
    if q>=0:
        return plus(*(qm(single(a,c,f+j),sign(j)*comb(q,j))for j in range(q+1)))
    # z -> 1-z exchanges u and 1-u. Instead of expanding all powers of
    # 1-u, use the symmetric recurrence for the only two inverse moments.
    K=qm(ix(2),j=-1)
    if q==-2:
        Y=qm(ix(1),i=-1)
        # Azimuth mean becomes 1-m, exchange the two squared endpoints.
        G=plus(K,qm(mm(K),-1))
        H=plus(qm(G,-1+2*b+2*a*b+2*c*b),qm(K,-a*b),
               qm(plus(K,Y),a*b,i=2),qm(ix(0),-2*b-a*b-c*b))
        K=qm(H,1/(c*b-1),j=-2)
    else:assert q==-1
    if f==0:return K
    # z^f/(1-z)^k = z^(f-1)/(1-z)^k - z^(f-1)/(1-z)^(k-1)
    return plus(angular(a,c,f-1,q),qm(angular(a,c,f-1,q+1),-1))
