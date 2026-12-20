"""Appell F2 radial integral on the singular line with the 7-only boundary."""
from v20rb14 import *
from flint import acb_poly as AP
def parameters(h,key):
    k,p,n,a,b,d=key
    return 2*h+1+k,2*h+1+p,C(n),h+a,h+b,3*h+d

def face_seed(h,key):
    K,P,n,A,D,d=parameters(h,key)
    T=K+P
    return B(A,D)*B(n,T-n)/B(h,h)

def fundamental(h,key,N):
    # State: regularized boundary with lower parameter T+1, plus L^n (J,UJ,U^2 J).
    K,P,n,A,D,d=parameters(h,key);T=K+P
    k0,p0,n0,a0,b0,d0=key
    R=face_seed(h,key)
    B0=master(h,(p0,n0,a0,a0+b0,k0+p0+1),N)
    def residues(x):
        L=1-x
        M=Mat(6,6)
        for i in range(3):
            for j in range(3):M[i,j]=B0.A[i,j]*L-B0.B[i,j]*x
        # Phi=(1+theta/T) F, U Phi= -K(n+theta)/T F.
        M[3,0]=L*R;M[3,1]=L*R/T
        M[4,0]=-L*R*K*n/T;M[4,1]=-L*R*K/T
        M[3,3]=-n*x-L*d;M[3,4]=-1
        M[4,4]=-n*x-L*d;M[4,5]=-1
        M[5,0]=-(P+2*K+d+A)*M[4,0]-K*(n+d+A)*M[3,0]
        M[5,1]=-(P+2*K+d+A)*M[4,1]-K*(n+d+A)*M[3,1]
        # p(U)=x U(U+n-P)(D-d-U)-L(U+d)(U+d+A)(U+K)
        M[5,3]=L*d*(d+A)*K
        M[5,4]=L*(d*(d+A)+(2*d+A)*K)-x*(n-P)*(D-d)
        M[5,5]=L*(2*d+A+K)-x*(D-d-n+P)-n*x-L*d
        return M
    M0=residues(0);M1=-residues(1)
    I=eye(6)
    tot=Mat(6,1)
    for branch,sig in enumerate((C(0),A)):
        if branch:
            g=((-A).gamma()*(P+A).gamma()*P.rgamma()*(n+A).gamma()*n.rgamma()
                *T.gamma()*(T+A).rgamma()/B(A,D))
        else:g=C(1)
        phi=R*g
        F=g*T/(T+sig)
        Upp=-K*(n+sig)/(T+sig)*phi
        H=gauss(K,n+sig,T+sig)
        J=phi*H.beta(1,d+sig,N)
        V=phi-(d+sig)*J
        W=Upp-(d+sig)*V
        v=Mat([[F],[sig*F],[sig**2*F],[J],[V],[W]])
        assert all(abs(y)<R0('1e-30')for y in ((M0-I*sig)*v).entries())
        v*=half**sig
        tot+=v
        for i in range(1,2*N):
            v=(((i+sig)*I-M0).solve((((i-1+sig)*I-M0-M1)*v)/2)).mid()
            tot+=v
    return Sys(M0,M1,tot)

R0=R
if __name__=='__main__':
    from scipy.integrate import quad
    from scipy.special import beta,hyp2f1
    ctx.prec=338
    key=(0,0,1,-1,0,0)
    h=2.375
    F=fundamental(C('2.375'),key,164)
    def f(z,t):
        K=P=2*h+1
        A=h-1;B=h
        alpha=x*z*t/(1+t)
        y=hyp2f1(P,B,A+B+P,1-alpha)*beta(B,A+P)/beta(h,h)
        return z**(3*h-1)*(1+L*z*t)**(-K)*(1+t)**(-P)*y
    for x in (.21,.5,.73):
        L=1-x
        q=quad(lambda t:quad(lambda z:f(z,t),0,1,epsabs=5.e-13)[0],0,100,epsabs=5.e-12)[0]
        v=F.values([str(x)],145,True)[str(x)][3,0]/L
        print(x,v.str(15),q,float((v/q-1).real))
