"""Independent D-dimensional phase-space quadrature and mixed angular test."""
import json, time
from collections import defaultdict
from functools import lru_cache
from math import comb, gamma, exp
from flint import ctx, arb as R, arb_series as Jet
import numpy as np
from scipy.special import roots_jacobi
from v20master import root, calculate, cold, uv, edges

def direct(z,b,n):
    """Two energies t,k, two direction cosines. No Gauss contiguous reduction."""
    h=1+b
    def nodes(a,c):
        x,w=roots_jacobi(n,c,a)
        return (1+x)/2,w/(2**(a+c+1))
    t,w=nodes(1+4*b,b-2)
    k,q=nodes(2*b,2*b)
    X=(1-k)/(1-z*k)
    C=z*X*k
    x=t[:,None]*X
    y=t[:,None]*k
    g=z*x*y
    m=1-x-y+g
    U=x-g
    V=y-g
    J=t[:,None]*(1-C)/(1-z*k)
    measure=(w[:,None]*q*(J*(x*y)**2/2)
             *(z*(1-z)*(1-t[:,None]*C)/(1-z*k)**2)**b/t[:,None]*(1-t[:,None])**2)
    norm=exp(-2*np.euler_gamma*b)/(h*gamma(2*h))
    Z=(g*m/(U*V)).reshape(-1,1,1)
    u,dw=nodes(b-2,b-2)
    dw*=u**2*(1-u)**2
    nu,dq=roots_jacobi(n,b-.5,b-.5)
    angular_weight=(dw[:,None]*dq)/(dw.sum()*dq.sum())
    u=u[None,:,None]
    v=Z+(1-2*Z)*u-2*np.sqrt(Z*(1-Z)*u*(1-u))*nu
    @lru_cache(None)
    def angle(p,q,r,s):
        val=u**p*(1-u)**q*v**r*(1-v)**s
        return (val*angular_weight).sum(axis=(1,2)).reshape(x.shape)
    ret={}
    for i,(e,T) in enumerate(uv()):
        if not cold(e):
            continue
        grouped=defaultdict(float)
        for c,j,tup,num,den in T:
            grouped[c,tuple(int(a)-e.count(l) for a,l in zip(tup,edges))]+=num/den*b**j
        acc=np.zeros((3,n,n))
        for (c,(a,p,q,r,s,f)),fac in grouped.items():
            acc[c]+=fac*g**a*U**(p+q)*V**(r+s)*m**f*angle(p,q,r,s)
        external=(1-y)**e.count(13)*(1-x)**e.count(14)
        ret[i]=(norm*(acc*measure/external).sum(axis=(1,2))).tolist()
    return ret

def test_direct(z='0.5',b='6.375',orders=(12,20),N=80):
    ctx.cap=2
    total,ref=calculate(z,N,105,b)
    expected={i:[float(x[0]) for x in t] for i,t in ref.items()}
    details=[]
    for n in orders:
        out=direct(float(z),float(b),n)
        diffs={i:[abs(x-y)/max(abs(y),1.e-90) for x,y in zip(t,expected[i])]
               for i,t in out.items()}
        details.append(dict(n=n,integrals=out,scaled_errors=diffs,
                            maximum=max(max(d) for d in diffs.values())))
    return dict(z=z,b=b,N=N,reference=expected,checks=details)

def mixed(A,B,r,w,N):
    """b times the d-dimensional average of (L W)^-1, all b by recurrence."""
    b=Jet([0,1])
    rho=2*r/(B+r)
    tau=(B+r-w)/(2*r)
    g=Jet([1])
    psi=Jet([1])
    val=g
    for n in range(1,N+1):
        g=(n*tau*g+b*psi)/(n+2*b)
        val+=g*rho**n
        psi=psi*(n+b)/(n+2*b)
    return val*(1+2*b)/(2*A*(B+r))

def test_mixed():
    from v20four_sphere import Angular
    ctx.cap=3
    ctx.dps=90
    obs=[]
    for num,den,i,j in ((3,4,41,32),(7,8,43,36),(9,10,24,55)):
        z=R(num)/den
        x=R(i)/100
        y=R(j)/100
        g=z*x*y
        S=Angular(g,x-g,y-g)
        B=(x+y)/2
        r=(B*B-g).sqrt()
        for L in (5,6,9,10):
            V=y if L in (5,9) else x
            A=(x-g if L in (5,9) else y-g)/2
            k=z*V*(1-V)/(1-z*V)
            for H in (7,11):
                w=k if (L in (5,6))==(H==7) else x+y-k
                ref=S.pair(L,1,H,1)
                out=mixed(A,B,r,w,252)
                diff=[float(abs(out[d]-ref[d])) for d in range(3)]
                obs.append(dict(z=str(float(z)),x=i/100,y=j/100,L=L,H=H,
                                rho=float(2*r/(B+r)),errors=diff))
    return dict(N=252,points=obs,maximum=max(max(r['errors']) for r in obs))

def run():
    mixed_result=test_mixed()
    print('mixed',mixed_result['maximum'])
    rows=[test_direct(z) for z in ('0.35','0.5','0.65')]
    print('phase space',[[r['maximum'] for r in d['checks']] for d in rows])
    record=dict(mixed=mixed_result,phase_space=rows)
    (root/'results/v20master_check.json').write_text(
        json.dumps(record,indent=1)+'\n',encoding='utf8')
    return record

if __name__=='__main__':
    run()
