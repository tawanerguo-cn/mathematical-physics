"""Direct Gauss test of all 81 kernels at b=1/3. No contiguity relations in the reference."""
from v20r11tri_data import read,cache,results,Q
from v20r11tri_loop import loop
from functools import lru_cache
from flint import acb as C,ctx
from mpmath import mp
import json


def nodes(n):
    a,w=mp.gauss_quadrature(n,'legendre')
    for u,v in zip(a,w):
        x=C(str((u+1)/2))
        yield x**3,C(str(v/2))*3*x**2


def verify(K,n,t0,u0):
    t=C(t0);u=C(u0);r=t*(1-u)/(1-t*u)
    b0=Q(1,3);b=C(b0)
    T=list(nodes(n))
    a=1-t
    @lru_cache(None)
    def hyper(i,v,d,h):
        z=r*(T[i][0]if i>=0 else C(1))
        return (1-z).hypgeom_2f1(v,d+b,d+h+2*b)
    g=[(1-t*l)**b for l,w in T]
    H=[hyper(i,1,0,1)for i in range(n)]
    m=[1,a**b,a**b*hyper(-1,1,0,1)]
    for y,f in [(t,True),(r,True),(r,False)]:
        m.append(-b*y*sum(w*g[i]*(H[i]if f else 1)/(1-y*l)for i,(l,w)in enumerate(T)))
    def power(row):
        z=C(1)
        for f,i in zip((t,a,u,1-u,1-t*u),row):z*=f**i
        return z
    err={}
    for key in K:
        M,A,nu,eta=key
        c=1+nu[0]-A
        L,d=1+nu[1],1+nu[2]
        h=L+d-A
        v=sum(eta)+len(eta)
        y=C(0)
        for i,(l,w) in enumerate(T):
            f=((1-r*l)**(-v)if M[1]==1 else hyper(i,v,h,c))if v else C(1)
            y+=w*l**(L-1)*(1-l)**(d-1)*g[i]/(1-t*l)**A*f
        z=sum(C(p.u(b0)/p.v(b0))*power(e)*m[j]for (e,j),p in loop(*key)[2].items())
        err[str(key)]=float(abs((z-y)/y))
    print('Gauss',n,'max',max(err.values()),max(err,key=err.get),flush=True)
    return max(err.values())


if __name__=='__main__':
    mp.dps=75
    ctx.prec=250
    keys=sorted({(M,d,nu,eta)for c,M,j,m,W,Z,d,nu,eta,p in read()})
    assert len(keys)==81
    tests=[]
    for n,t,u in [(32,'.57','.24'),(42,'.43','.31')]:
        e=verify(keys,n,t,u)
        tests.append(dict(n=n,t=t,u=u,max_relative=e))
    assert max(x['max_relative']for x in tests)<2.e-16
    (results/'v20r11tri_loop_check.json').write_text(json.dumps(dict(kernels=len(keys),b='1/3',tests=tests),indent=1)+'\n',encoding='utf8')
