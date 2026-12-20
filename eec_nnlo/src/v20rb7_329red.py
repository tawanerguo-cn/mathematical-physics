"""Direct Schwinger and radial checks for the crossed two-triple bridge."""
from scipy.integrate import quad
from scipy.special import gamma,hyp2f1
from math import factorial

def direct(I,J,P,x,R,S):
    D=1-x*R
    E=1-x*S
    K=1-x*R*S
    L=1-x
    # a=A/(1-A), c=C/(1-C), with w absorbed in a and W in c.
    def outer(A):
        def inner(C):
            k=K*(1-A)*(1-C)+D*A*(1-C)+E*C*(1-A)+L*A*C
            return (A**(I-1)*C**(J-1)*(1-A)**(P-I-1)*(1-C)**(P-J-1)/k**P)
        return quad(inner,0,1,epsabs=1e-13,epsrel=1e-12)[0]
    return quad(outer,0,1,epsabs=1e-13,epsrel=1e-12)[0]/factorial(I-1)/factorial(J-1)

def gauss(I,J,P,x,R,S):
    D=1-x*R
    E=1-x*S
    K=1-x*R*S
    z=x*(1-R)*(1-S)/(D*E)
    return gamma(P-I)*gamma(P-J)/gamma(P)**2*K**(I+J-P)/(D**I*E**J)*hyp2f1(I,J,P,z)

def radial(P,x,w,a):
    # m=n=0, nu=2P-5 is the last step of the triangular recurrence.
    # Take u=a*t/w, v=(1-a)*t/(1-w) to integrate at fixed ray.
    nu=2*P-5
    def terms(t):
        R=1-a*t/w;S=1-(1-a)*t/(1-w)
        D=1-x*R;E=1-x*S
        K=1-x*R*S
        z=x*(1-R)*(1-S)/(D*E)
        M=K**(2-P)/(D*E)*hyp2f1(1,1,P,z)
        lower=K**(1-P)*(1/D+1/E)
        return t*(1-t)**nu*M,t*(1-t)**(nu+1)*lower*(P-1)/(nu+1)
    return tuple(quad(lambda t:terms(t)[k],0,1,epsabs=1e-14,epsrel=1e-13)[0]for k in (0,1))

def check():
    for I,J in [(1,1),(1,3),(2,2),(3,2)]:
        args=(I,J,6.55,.44,.6,-.2)
        assert abs(direct(*args)/gauss(*args)-1)<2e-11
    for a in (.11,.41,.86):
        y,z=radial(4.26,.4,.35,a)
        assert abs(y/z-1)<2e-12

if __name__=='__main__':
    check()
    print('Independent crossed-pair quadratures passed.')


