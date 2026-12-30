"""Uniformly separated two-centre subtraction and direct CDR checks of the crossed angular convolution."""
from scipy.special import beta,hyp2f1,roots_jacobi,roots_legendre,psi,betaincinv
from scipy.stats import qmc
from v7energy import root
import numpy as np
import json,sys
def calc(T,d,N):
    D=1-T;h=1+d;m=2*h-1
    B=beta(h,h)
    def K(p):return 2*m/d*hyp2f1(1,1,h,1-p)
    def F(x):return beta(m,m)*hyp2f1(m,m,2*m,1-x)
    def C(x):return (1-x)/x*F(x)
    # Exact subtraction of two separated, singular angular centres.
    u,w=roots_legendre(N);r=(1+u)/2
    x=r*r;ww=w*r
    k=2*(psi(1)-psi(m))
    Cbar=(1/d**2+k/d+ww@(x**(d-1)*((1-x)**h*F(x)+np.log(x)-k)))/B
    if d>1:
        # for large d avoid capping cancellation in shifted logs
        Cbar=(ww@((x*(1-x))**d*C(x)))/B
    g,y=roots_jacobi(N,h-1.5,h-1.5)
    y/=y.sum()
    X=x[:,None]
    P=D+(1-2*D)*X+2*g[None,:]*np.sqrt(D*T*X*(1-X))
    cross=((C(X)-C(D))*(K(P)-K(D))+(K(X)-K(D))*(C(P)-C(D)))*P/(P+X)
    E=ww@((x*(1-x))**d*(cross@y))/B
    return (E+C(D)*m*m/d**2+K(D)*(Cbar-C(D)))/beta(2*h,h)
def direct(T,h,k,seed):
    a,b,c,d,e,f=qmc.Sobol(6,scramble=True,seed=seed).random_base2(k).T
    # New two independent directions vs. a sequential isotropic decay
    w=betaincinv(2*h,2*h,a)
    s=b**(1/(2*h-1));x=np.sqrt(1-s*s)
    t=c**(1/(2*h-1));y=np.sqrt(1-t*t)
    A=2*np.pi*d;B=2*np.pi*e
    C=2*betaincinv(h-1,h-1,f)-1
    alpha=2*np.arcsin(np.sqrt(T))
    X=(1-x*np.cos(A))/2
    Y=(1-y*np.cos(B-alpha))/2
    U=(1-x*y*np.cos(A-B)-s*t*C)/2
    value=U/((1-U)*X*Y*w*(1-w))*(beta(2*h,2*h)/beta(2*h,h))/(1-w*U)**(2*h-1)
    # v8gram variables with all reflection directions already integrated
    l=betaincinv(h,2*h,a)
    R=l+(1-l)*betaincinv(h,h,b)
    x=betaincinv(h,h,c)
    B=2*betaincinv(h-.5,h-.5,d)-1
    g=2*betaincinv(h-.5,h-.5,e)-1
    Q=R+T*(1+l-2*R)+2*B*np.sqrt(T*(R-l)*(1-R)*(1-T))
    xi=l*T/(R*Q);A=R*Q/T
    y=x+(1-2*x)*xi+2*g*np.sqrt(x*(1-x)*xi*(1-xi))
    d1=R*x*Q*y/T;d2=R*(1-x)*Q*(1-y)/T;d3=(1-R)*(1-Q)/T
    v=A-l;p=v+d1-d2;j=1/T-1-v-d3
    D1=4*v*d1-p*p;D2=4*v*d3-j*j
    z=(R*x*(1-Q)+Q*y*(1-R))/T+(-p*j+C*np.sqrt(D1*D2))/(2*v)
    ref=l/(R*x*Q*(1-y)*z*(1-l-z))
    return [float(np.mean(q)) for q in (value,ref)]
def run():
    out={'type':'Spectator average only. delta=h-1=-epsilon.'}
    for T in (.12,.5,.86):
        checks=[]
        D=1-T
        for d in (.01,.002,.0004,.00008):
            a,b=[calc(T,d,N) for N in (100,200)]
            L=(D*d**3*b/4-1)/d
            target=6.5+.5*np.log(D)
            checks.append(dict(delta=d,leading_norm=D*d**3*b/4,subleading=L,expected=target,scaled_grid_diff=abs(b-a)/abs(b)))
        print(T,L,target,flush=True)
        assert abs(L-target)<.003
        h=3.5
        truth=calc(T,h-1,240)
        vals=np.array([direct(T,h,15,i+211) for i in range(16)])
        mean=vals.mean(0);sd=vals.std(0,ddof=1)/4
        print(T,truth,mean,sd,flush=True)
        out[str(T)]=dict(checks=checks,h=h,conv=truth,means=mean.tolist(),standard_errors=sd.tolist(),sampling='16 independently scrambled Sobol blocks, each 2^15, seeds 211 ... 226. Same random coordinates between methods.')
        (root/'results/v9ellcross.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
