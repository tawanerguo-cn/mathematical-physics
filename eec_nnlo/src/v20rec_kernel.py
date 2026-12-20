"""Cauchy transform and analytic continuation of the recoil energy integrals."""
from collections import defaultdict
from math import comb
from functools import lru_cache
from flint import arb
from v20rv_fuchs import Sys,C,ctx,gauss,eye,Mat,blocks,stack,B,half
from v20rec_exact import numeric,load
from v20rec import colors

angles=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99','C_parameter']
def normalization(h):
    return (-3*arb.const_euler()*(h-1)).exp()*(h.gamma()*(2*h).rgamma())**3*B(2*h,h)/(2*h*B(h,h))

def integral(S,a,b,N):
    return S.left(a,b,N)+S.flip().left(b,a,N)

def analytic_left(S,a,b,N,init):
    I=eye(S.A.nrows())
    term=init*half**a
    v=term/a
    for j in range(1,N):
        term=(I*j-S.A).solve((I*(j-b)-S.A-S.B)*term).mid()/2
        v+=term/(a+j)
    return v

def cauchy(S,a,b,k,N,mu=None):
    # F(x) = int t^(a-1) (1-t)^(b-1) (1-x*t)^(-k) S(t) dt
    # Series at zero and Fuchsian system for (F,theta F), normalized at 1/2.
    I=eye(S.A.nrows())
    k=C(k)
    D=S.A+I*a
    E=D+S.B+I*b
    v=integral(S,a,b,N+28) if mu is None else mu
    y=v
    dy=v*0
    for n in range(N+18):
        v=(E+I*n).solve(D*v+v*n).mid()*((k+n)/(2*(n+1)))
        y+=v;dy+=v*(n+1)
    zero=I*0
    return Sys(blocks(zero,I,zero,I-E),blocks(zero,zero,-D*k,S.B+I*(b-1-k)),stack(y,dy).mid())

def scalar(h,key,N):
    g,a,d,m,cy,cx,n=key
    L=2*h+1+g+a+n; R=2*h+m; J=2*h+1+g+d
    F=L+R+cy; D=R+cy+a; K=D+J
    fac=B(L,R)
    if cx==0:
        fac*=B(F,J)
        Y=gauss(F,K,F+J)
    else:
        assert cx==-1
        H=gauss(1,L,L+R)
        mu=analytic_left(H,F,J,N+28,Mat([[1],[0]]))+H.flip().left(J,F,N+28)
        Y=cauchy(H,F,J,K,N,mu)
    return fac,Y,g+n,D

def combine(T,b):
    terms=defaultdict(lambda:defaultdict(int))
    for (g,a,d,m,cy,cx,atom),coeff in numeric(T,b).items():
        assert not atom
        for n in range(d+1):
            v=comb(d,n)*(-1)**n
            for k,mul in coeff.items():terms[g,a,d,m,cy,cx,n][k]+=v*mul
    return terms

def evaluate(h,S,p,q,N,pts):
    out={}
    if 'C_parameter' in pts:
        out['C_parameter']=6*S.beta(h+1+p,h+1+q,N+28)
    for s,y in S.values([z for z in pts if z!='C_parameter'],N).items():
        z=C(s)
        out[s]=y*z**p*(1-z)**q*(z*(1-z))**(h-1)
    return out
def raw(b,T,N,pts=angles):
    h=1+b
    terms=combine(T,b)
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    norm=normalization(h)
    for k,coeff in terms.items():
        try:
            fac,Y,p,q=scalar(h,k,N)
            assert Y.v[0,0].is_finite()
            vals=evaluate(h,Y,p,q,N,pts)
            assert all(v.is_finite() for v in vals.values())
        except Exception:
            print('failed',k,b,flush=True);raise
        for s,v in vals.items():
            u=v*fac*norm
            for (i,c),x in coeff.items():out[s][i,c]+=u*x
    return out

if __name__=='__main__':
    from time import perf_counter
    ctx.prec=256
    for name in ['plain','mixed5','already_in_v18']:
        T=load(name)
        for N in [60,100]:
            start=perf_counter()
            data=raw(C('.024'),T,N)
            print(name,N,round(perf_counter()-start,3),sum(data['0.5'].values()).str(22),
                sum(data['C_parameter'].values()).str(22),flush=True)
