"""Constructive crossed-triple cut IBP, with polynomial multipliers.

Specialise b,rho to exact rationals here. All formulae work over Q(b,rho).
"""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from flint import fmpq as Q, fmpq_mpoly_ctx as Ring
from collections import defaultdict
from pathlib import Path
import json
from math import prod,comb,factorial
from functools import lru_cache
ctx=Ring.get(('x','s','v'))
x,s,v=ctx.gens();u=v-1
one=ctx.constant(1);zero=ctx.constant(0)
results=Path(__file__).resolve().parents[1]/'results'
def rise(a,n):
    if n>=0:return prod((a+i for i in range(n)),start=Q(1))
    return 1/rise(a+n,-n)
def choose(a,n):return rise(a+1-n,n)/factorial(n) if n>=0 else Q(0)
def add(*args):return tuple(sum(L,zero)for L in zip(*args))
def scale(k,W):return tuple(h*k for h in W)
empty=(zero,)*3
def mult(i,P):return tuple(P if j==i else zero for j in range(3))

@lru_cache(None)
def constants(c,b):
    import sympy as sy
    data=json.loads((results/'v20rfamix_sources.json').read_text('utf8'))[str(c)]
    def num(w):return Q(str(sy.sympify(w).subs('b',sy.Rational(str(b)))))
    S={tuple(map(int,key.split(','))):{int(k):num(w)for k,w in t.items()}for key,t in data['S'].items()}
    return S,num(data['C']),[{int(k):num(w)for k,w in data['Psi'][str(i)].items()}for i in (0,1)]
def build_J(N,i,c,b,rho):
    _,C,Psi=constants(c,b)
    p=-4-N-7*b+2*rho;a=1+3*b;L=p+b
    h=Q(1)if i else b
    F=v-x*u+s*v**i
    def N0(l,m,j):return x**l*v**m*s**j*F
    def image(W):
        fs,fx,fv=W
        return F*(p*fs+s*fs.derivative(1)+(a+1)*fx+x*fx.derivative(0)
                  +(b*v+h*u)*fv+u*v*fv.derivative(2))+b*(
                  s*v**i*fs-x*u*fx+u*v*(1-x+i*s)*fv)
    def D(l,m,j=0):
        t=x**l*v**m*s**j
        return t,t,zero
    def R(l,m):
        # (m+h+L+b-i*p) N[l,m+1,0] - (m+h+L+a+1+l-i*p) N[l,m,0]
        t=x**l*v**m
        return (1-i)*t*u,-t,t
    def reduce_N(m,j=0):
        # N[0,m,j] = r*N[0,0,0] + image(W).
        r=Q(1);W=empty
        while j:
            t=v**(m+1-i)*s**(j-1)
            d=L+a+1+j
            W=add(W,scale(r/d,add(D(0,m,j),mult(0,t))))
            r*=-(p+j-1)/d
            m+=1-i;j-=1
        while m:
            d=m-1+h+L+b-i*p
            W=add(W,scale(r/d,R(0,m-1)));r*=(d+a+1-b)/d;m-=1
        return r,W
    def reduce_x(k):
        # b*x*v^k = r*N[0,0,0] + image(W).
        m=max(k-1,0);d=m+h+L+b-i*p;t=a+2-b
        U=add(scale(L+a+2,R(1,m)),scale(-d,D(1,m+1)),
              scale(d+t,D(1,m)),mult(1,d*v**(m+1)))
        z,W=reduce_N(m+1)
        r=d*(a+1)/t
        W=add(scale(-1/t,U),scale(r,W))
        r*=z
        if not k:
            W=add(W,mult(1,one));r-=a+1
        return r,W
    def master():
        r,W=reduce_N(0,N)
        return (p+N)*r,add(scale(p+N,W),mult(0,-s**N))
    z=1+N+3*b-rho
    g=(-1)**N*C*choose(z,N)
    k=N*(1-i)
    r,W=reduce_N(k)
    source=g*N0(0,k,0)
    W=scale(g,W);r*=g
    if N:
        for m,w in Psi[i].items():
            k=(N-1)*(1-i)+m
            g=(-1)**(N-1)*choose(z,N-1)*w
            a0,U=reduce_x(k)
            source+=g*b*x*v**k
            W=add(W,scale(g,U));r+=g*a0
    z0,W0=master()
    q=b*r/z0
    W=add(W,scale(-q/b,W0))
    assert source==image(W)-q*s**(N+1)*v**i
    # Compare with the direct moment projection of v20rfamix_master.jet.
    t=h-1-i*p
    def D0(k):return rise(L+t+a+2,k)/rise(L+t+b+1,k)
    body=C*choose(z,N)*D0((1-i)*N)
    if N:
        body-=choose(z,N-1)*(a+1)/(a+2-b)*sum(
            w*(L+t+b+k+(1-i)*(N-1))*D0(k+(1-i)*(N-1))for k,w in Psi[i].items())
    lift=rise(2+3*b-2*rho,N)/rise(4+7*b-2*rho,N)
    if not i:lift*=rise(5+4*b-2*rho,N)/rise(3+2*b-2*rho,N)
    assert q==b*body*lift/p
    return q,W

def build_S(N,i,c,b,rho):
    # u-Laurent coefficients and radial powers (J/y)^j.
    S,_,_=constants(c,b)
    z=1+N+3*b-rho
    out=[];coeff=Q(0);exact=Q(0)
    for j in (2,3):
        k=N+j-3
        if k<0:continue
        F=defaultdict(Q);weights=defaultdict(Q)
        for m,w in S[j,i].items():
            for h in range((1-i)*k+1):F[m+h]+=choose(z,k)*w*comb((1-i)*k,h)
            if not i:
                exact+=choose(z,k)*w*(-1 if m%2 else 1)*rise(2*b-1,m)*rise(b,k)/rise(3*b-1,k+m)
        original=F.copy()
        if i:
            for m,w in F.items():weights[m-1]=w/(m-1+2*b)
        else:
            for m in range(max(F,default=0),0,-1):
                weights[m-2]=F[m]/(m-2+3*b)
                F[m-1]-=weights[m-2]*(m-2+2*b)
            weights[-2]=F[-1]/(2*b-2)
            F[0]-=weights[-2]*(3*b-2)
            coeff+=F[0];original[0]-=F[0]
        for m,w in weights.items():
            original[m+1]-=(m+2*b)*w
            if not i:original[m+2]-=(m+3*b)*w
        assert not any(original.values()),original
        out.append((j,dict(weights)))
    assert coeff==exact
    R=[];L=defaultdict(Q);L[0]=coeff
    for j in range(1,N+1):
        A=2+3*b+N-j-2*rho;B=5+7*b+N-j-2*rho
        w=coeff/B;R.append(w)
        L[j-1]-=B*w;L[j]+=A*w
        coeff*=A/B
    L[N]-=coeff
    assert not any(L.values())
    return coeff,out,R
def check():
    counts=defaultdict(int)
    sample=[]
    for b,rho in [(Q(-2,17),Q(1,23)),(Q(5,31),Q(-3,29))]:
        for n in (0,1,2,3,4,7,12):
            for i in (0,1):
                for c in (0,1,2,4):
                    p,W=build_J(n,i,c,b,rho)
                    q,U,L=build_S(n,i,c,b,rho)
                    counts['J']+=1;counts['S']+=1
                    sample.append([str(b),str(rho),n,i,c,str(p),str(q),[len(z)for z in W]])
    return dict(counts=counts,columns=['b','rho','N','i','color','beta','alpha_by_direction','J_terms'],data=sample)
if __name__=='__main__':
    H=check();print(H['counts'],flush=True)
    (results/'v20rfglobal_cut.json').write_text(json.dumps(H,separators=(',',':'))+'\n','utf8')
