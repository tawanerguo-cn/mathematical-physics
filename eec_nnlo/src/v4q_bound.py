"""Rational binomial partial sums and rigorous sector tails for finite masters."""
from itertools import combinations
from math import prod,lcm,comb,factorial
import json
from flint import arb,ctx,fmpz_mpoly_ctx
from v4q_eps import sectors,edges
from v4q_ibp import Reduction,F,POINTS,point,ROOT

def coeff(n,links,weights,sector,N):
    e,f,a,b=sector
    a=tuple(map(int,a));b=tuple(map(int,b))
    alpha=2 if n==5 else 1
    beta=n-2*alpha
    C=fmpz_mpoly_ctx.get(tuple('xyzw'[:n-1]))
    Z=C.constant(0);O=C.constant(1)
    def mon(m):
        return C.term(1,tuple(map(int,m)))
    def scale(t,d):
        x=sum((v for v,row in zip(t,d) if not any(row)),F(0))
        y=sum(t,F(0));h=(x+y)/2
        return (y-x)/(y+x),h,[v/h for v in t]
    r,U,P=scale(weights,e)
    s,V,R=scale([weights[i]*weights[j]*v for i,j,v in links],f)
    rho=max(r,s)
    H=lcm(*(int(v.q) for v in P+R))
    X=H-sum((int(H*v)*mon(row) for v,row in zip(P,e)),Z)
    Y=H-sum((int(H*v)*mon(row) for v,row in zip(R,f)),Z)
    XY=X*Y
    shift=Y-2*X
    prev=[Z,Z,Z]
    cur=[O,Z,Z]
    total=cur
    for m in range(N):
        A=(m+beta)*X+(m+alpha)*Y
        B=-m*(m+alpha+beta-1)*XY
        nxt=[A*cur[j]+B*prev[j]+(shift*cur[j-1]+m*XY*prev[j-1] if j else Z)
             for j in range(3)]
        total=[(m+1)*H*q+v for q,v in zip(total,nxt)]
        prev,cur=cur,nxt
    M=factorial(N)*H**N
    contrib=[F(0) for i in range(3)]
    for k,poly in enumerate(total):
        for ex,c in poly.terms():
            g=[F(1+j+u) for j,u in zip(ex,a)]
            t=[v/r for v,r in zip(b,g)]
            u=sum(t)
            base=F(c)/prod(g)
            contrib[k]+=base
            if k<=1:contrib[k+1]+=base*u
            if k==0:contrib[k+2]+=base*(u*u+sum(v*v for v in t))/2
    factor=prod(weights)/(U**beta*V**alpha)
    T=U**2/V
    L=arb(T).log()
    terms=[arb(v*factor/M) for v in contrib]
    values=[terms[0],terms[1]+terms[0]*L,terms[2]+terms[1]*L+terms[0]*L*L/2]
    # Disk radius 1/4. Each rising factorial divided by m! bounded by C(m+2,2).
    # For n=3, both bounds can be tightened to C(m+1,1).
    j=3 if n==3 else 5
    assert rho*(N+j+2)<N+2
    tail=comb(N+1+j,j)*rho**(N+1)/(1-rho*(N+j+2)/(N+2))
    bound=factor*max(T,1/T)*prod(1/(1+u-F(v,4)) for u,v in zip(a,b))*tail
    return values,bound,rho

def certified(key,r,weights,N=100):
    n,links=edges(key,r.mass)
    assert len(weights)==n and min(weights)>0
    z=[arb(0)]*3
    err=F(0);rho=F(0)
    for item in sectors(n,links):
        t,u,q=coeff(n,links,tuple(map(F,weights)),item,N)
        err+=u
        z=[a+b for a,b in zip(z,t)]
        rho=max(rho,q)
    return z,[err*4**i for i in range(3)],rho

def run():
    ctx.prec=180
    N=100
    key=(0,3,12,15)
    r=Reduction(point(POINTS[1]))
    w=[5,2,2]
    sums,errs,rho=certified(key,r,w,N)
    saved=json.loads((ROOT/'results/v4q_eps.json').read_text())['points'][1]
    ref=next(v for k,v in saved['masters'] if tuple(k)==key)
    out=dict(key=key,S=saved['S'],weights=w,N=N,rho=str(rho),sums=[str(v) for v in sums],
             bounds=[str(arb(t)) for t in errs],reference=ref)
    for x,y,e in zip(sums,ref,errs):
        print(x,'+',arb(e),'vs',y,flush=True)
        assert abs(x-arb(y))<arb(e)
    (ROOT/'results/v4q_bound.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
