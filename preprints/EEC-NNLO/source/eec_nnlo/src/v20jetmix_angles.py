"""Check all unintegrated angular moments by an independent Feynman integral."""
import numpy as np
from scipy.special import gamma,beta,betainc,hyp2f1,roots_jacobi
from functools import lru_cache
from math import prod
from collections import defaultdict
from v20jetmix import read,expand,results
from v20jetmix_check import branches
import json

def raw(b,t,R,S,n):
    h=1+b;Y=1-t
    p=R/Y;q=R/t
    s,w=roots_jacobi(n,0,b-1);s=(1+s)/2;w=w*2**(-b)
    # Independent scalar propagators, normalized with Gamma(2b)Gamma(1-2b).
    @lru_cache(None)
    def scalar(m):
        c=(p+q)/(1+q);z=q*q/((1+q)*(p+q))
        return (-1)**(m+1)*c**(2*b-m)/(1+q)*hyp2f1(m-2*b,1-m+2*b,h,z)
    @lru_cache(None)
    def first(m,e):
        if e==0:return scalar(m)
        if e==1:return -(scalar(m-1)+p*scalar(m))/q
        assert e==-1
        # K_m=integral_q^infinity -d_p A_m(p,g) dg.
        # Separate the two noninteger endpoint branches before quadrature.
        def args(u):
            g=(q+p/(1+p))/u-p/(1+p)
            d=(p+g)/(1+g)
            y=(p+(1+p)*g)/((p+g)*(1+g))
            return y,d
        cut=.15
        x,z=roots_jacobi(n,0,0);x=(1+x)/2;z=z/2
        A=3*b-m;B=m-b;C=1+b
        K=gamma(C)*gamma(1-b)/(gamma(C-A)*gamma(C-B))
        D=gamma(C)*gamma(b-1)/(gamma(A)*gamma(B))
        u=cut*s;v,d=args(u)
        J=K*cut**b*np.dot(w,(v/u)**b*d**(2*b-m)*hyp2f1(A,B,b,v))
        u=cut*x;v,d=args(u)
        J+=D*cut*np.dot(z,(v/u)*d**(2*b-m)*hyp2f1(C-A,C-B,2-b,v))
        u=cut+(1-cut)*x;v,d=args(u)
        J+=(1-cut)*np.dot(z,v**b/u*d**(2*b-m)*hyp2f1(A,B,C,1-v))
        return (-1)**(m+1)*(m-2*b)*J/(1+p)
    @lru_cache(None)
    def second(l,k):
        mu=t*Y*(1+S)/S
        if l>=0 and k>=0:
            z=-mu**b/S
            return np.array([z,Y*z,(Y*Y-mu)*z])
        assert min(l,k)==-1
        a=Y if l<0 else t
        d=mu+a*a*(1-s)
        u=a*s if l<0 else 1-a*s
        z=b*w*d**(b-1)/S
        return np.array([sum(z),sum(z*u),sum(z*(u*u-h*d*s/b))])
    def full(D):
        a,l,e,m,k=D
        z,u,l2=second(l,k)
        d=-a-l-k
        if m:
            assert max(l,k)<=0
            return (z*first(d,e)+l2*first(d-1,e)
                    -u*(first(d,e)+first(d-1,e)-first(d,e+1)))
        if k==1:z=l2-2*u+z
        if l==1:z=l2
        return z*first(d,e)

    data=[t,R,Y];i,j,k=order=tuple(np.argsort(-np.array(data)))
    A=np.array([data[j]/data[i]]);B=np.array([data[k]/data[j]])
    vals=sum(x*B**(r*b) for r,x in branches(order,A,B,b))
    Z,U,V,L=vals[:,0]
    ww=(L+U)/(p+1)
    errK=abs(first(0,-1)/ww-1)
    errUV=max(abs(U/((1+q)*scalar(0))-1),abs(V/((p+q)*scalar(1))-1))
    def Sval(a):
        if a is None:return (t*Y*S*(1+S))**b
        return (a+S)**(2*b)*b*beta(b,b)*betainc(b,b,(1-a)*S/(a+S))
    errs=[];g1=defaultdict(float);g2=defaultdict(float)
    for J,P in read().items():
        for col,l,X,D,p0,q0 in P:
            x,r,y,a=X
            direct=full(D)*t**(x+1)*R**(r+2)*Y**y*S**(a+1+2*b)
            direct/=(1+R)**J.count(7)*(1+S)**J.count(13)
            out=0.
            for (op,m,Q),v in expand(J,tuple(X),tuple(D)).items():
                num=prod(u**e for u,e in zip([t,Y,R,1+R,t+R,Y+R,S,1+S,(t if op else Y)+S],Q))
                S0=Sval((t if op else Y)if m%2 else None)
                out+=num*float(sum(float(x)*b**l0 for l0,x in enumerate(v.coeffs())))*vals[m//2,0].real*S0/(1-b)
            errs.append(abs(direct-out)/(1+abs(direct)))
            g1[J,col]+=p0/q0*b**l*direct;g2[J,col]+=p0/q0*b**l*out
    return dict(b=b,t=t,R=R,S=S,n=n,records=len(errs),scaled=float(max(errs)),
        UV=float(errUV),K=float(errK),group_scaled=float(max(abs(x-g2[k])/(1+abs(x))for k,x in g1.items())))
def run():
    out=[]
    for conf in [(.33,.36,.83,1.17),(.27,.79,2.1,.26),(.31,.21,.13,.61)]:
        for n in (16,40):
            row=raw(*conf,n)
            print(row,flush=True)
            out.append(row)
    (results/'v20jetmix_angles.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

