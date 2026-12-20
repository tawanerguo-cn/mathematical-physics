"""Numerical check of every native N=1 angular pattern.
Shift the spectator momentum with a Feynman parameter before contracting
the 13 numerator. This avoids any angular average about the 02 direction.
"""
from collections import defaultdict
from math import comb,prod
from functools import lru_cache
import json
import numpy as np
from scipy.special import roots_jacobi,gamma,beta,betainc,hyp2f1
from v20jetmix_check import branches
from v20rfnative import kernel,native,results,b as var

@lru_cache(None)
def patterns(extended):
    T={tuple(d)for J,P in native()for c,j,x,d,v,q in P}
    if extended:
        from v20rfamix_base import rows
        for tag in ('direct','J','S'):
            T.update(d for I,J,l,P in rows(tag,False)if I==(7,13)for c,j,x,d,v,q in P)
    return T

def check(b,t,R,S,n,extended=False):
    h=1+b;Y=1-t
    p=R/Y;q=R/t
    mu=t*Y*(1+S)/S
    s,w=roots_jacobi(n,0,b-1)
    s=(1+s)/2;w*=2**(-b)
    x,z=roots_jacobi(n,0,0)
    x=(1+x)/2;z/=2

    @lru_cache(None)
    def scalar(m):
        c=(p+q)/(1+q);u=q*q/((1+q)*(p+q))
        return (-1)**(m+1)*c**(2*b-m)/(1+q)*hyp2f1(m-2*b,1-m+2*b,h,u)

    @lru_cache(None)
    def first(m,e):
        if e>=0:
            return sum(comb(e,i)*p**(e-i)*scalar(m-i) for i in range(e+1))*(-1/q)**e
        assert e==-1
        # Integrate -d_p A_m(p,g) on q<g<infinity as in v20jetmix_angles.
        def args(u):
            g=(q+p/(1+p))/u-p/(1+p)
            return (p+(1+p)*g)/((p+g)*(1+g)),(p+g)/(1+g)
        cut=.15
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

    def direct(d):
        a,l,e,f,k=d
        # Shift w = c uhat + a. Variables A=a^2, u=a.uhat, v=sqrt(D) a.e, D, E.
        if min(l,k)>=0:
            c=Y
            def moment(j,g):return -mu**b*(-mu)**j*g/S
        else:
            assert min(l,k)==-1
            shift=Y if l<0 else t
            c=s*Y if l<0 else 1-s*t
            u=mu+shift**2*(1-s)
            def moment(j,g,u=u):
                return (b+j)*np.dot(w,g*(-s*u)**j*u**(b-1))/S
        A=(1,0,0,0,0);U=(0,1,0,0,0);V=(0,0,1,0,0)
        D=(0,0,0,1,0);E=(0,0,0,0,1);O=(0,)*5
        L={A:1,U:2*c,O:c*c}
        M={A:1,U:2*(c-1),O:(c-1)**2}
        F={O:1-c,D:c*(c-1),E:c,(1,0,0,1,0):1,(0,1,0,1,0):2*c,V:-2}
        P={O:1}
        for rank,T in ((l,L),(k,M),(f,F)):
            for _ in range(rank):
                Q=defaultdict(float)
                for g,y in P.items():
                    for j,z0 in T.items():
                        Q[tuple(i+r for i,r in zip(g,j))]+=y*z0
                P=Q
        ans=0
        for (i,u,v,r,y),g in P.items():
            if (u+v)%2:continue
            m=-a-l-k-r
            if u+v==0:ans+=moment(i,g)*first(m,e+y)
            else:
                assert u+v==2
                if u==2:ang=first(m,e+y)
                elif v==2:ang=first(m-1,e+y)
                else:ang=(first(m,e+y)+first(m-1,e+y)-first(m,e+y+1))/2
                ans+=moment(i+1,g)*ang/(2*h)
        return ans*S**(2*b)

    data=[t,R,Y];i,j,k=order=tuple(np.argsort(-np.array(data)))
    A=np.array([data[j]/data[i]]);B=np.array([data[k]/data[j]])
    vals=sum(g*B**(r*b)for r,g in branches(order,A,B,b))[:,0].real
    @lru_cache(None)
    def sval(a):
        if a is None:return (t*Y*S*(1+S))**b
        return (a+S)**(2*b)*b*beta(b,b)*betainc(b,b,(1-a)*S/(a+S))
    # At N=1 these factors clear all b denominators. The remaining
    # numerator has degree at most four or six, respectively.
    C=(1+var)*(1+2*var)*(1+3*var)
    common=(1+b)*(1+2*b)*(1+3*b)*(1-b)
    if extended:
        C*=(2+3*var)*(2-var)
        common*=(2+3*b)*(2-b)
    def projected(d):
        ans=0
        for (o,i,M),g in kernel(d).items():
            u=t if o else Y
            r=prod(x**a for x,a in zip((t,Y,R,1+R,t+R,Y+R,S,1+S,S+u,1+R+S),M))
            a=(g*C).coeffs()
            assert len(a)<=(7 if extended else 5),(d,M,g,a)
            ans+=sum(float(x)*b**j for j,x in enumerate(a))*r*vals[i//2]*sval(u if i%2 else None)
        return ans/common
    err=[]
    for d in sorted(patterns(extended)):
        y=direct(d);v=projected(d)
        err.append((float(abs(y-v)/(1+abs(y))),d))
    val,key=max(err)
    return dict(b=b,t=t,R=R,S=S,n=n,patterns=len(err),max_scaled=val,worst=key)

def run(extended=False):
    records=[]
    for conf in ((.33,.36,.83,1.17),(.27,.79,2.1,.26),(.31,.21,.13,.61)):
        for n in (16,40):
            rec=check(*conf,n,extended)
            print(rec,flush=True)
            records.append(rec)
    f='v20rfnative_angles_full.json'if extended else 'v20rfnative_angles.json'
    (results/f).write_text(json.dumps(records,indent=1)+'\n',encoding='utf8')
    assert max(x['max_scaled']for x in records if x['n']==40)<1.e-9
if __name__=='__main__':
    import sys
    run('--extended'in sys.argv)
