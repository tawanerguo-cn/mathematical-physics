"""Restore the common Gamma factors and sum the exact ordered Euler periods."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backm2_dibp import *
from v20mzv import convergent
import sympy as sp
N=5
e=sp.Symbol('delta')
def trunc(v):
    y=sp.expand(v)
    return sum(y.coeff(e,k)*e**k for k in range(3))

def compositions(n):
    if not n:yield ()
    for i in range(1,n+1):
        for u in compositions(n-i):yield (i,)+u

@cache
def zeta(q):
    w=sum(((0,)*(k-1)+(1,)for k in q),())
    return (-1)**len(q)*convergent(N)[w]

@cache
def hyp(flip,sw):
    # sum ((b)_n)^2 (a*b)_n / [(1+b)_n (c*b)_n n!].
    (v,t),_=slopes(sw,flip);a=v+t*e;c=3-e
    def f(i):return (1+a-c)if i==1 else (1-c)*(a-c)*(-c)**(i-2)
    v=[sp.S.One,sp.S.Zero]
    for n in range(2,N+1):
        z=sum((-1)**j*zeta((j+2,)+u)*prod(map(f,u))
              for j in range(n-1)for u in compositions(n-2-j))
        v.append(trunc(z*a*(1+e/3+e**2/9)/3))
    return v

@cache
def signatures(sw,k):
    sign=1 if odd else 2*sw-1
    # Euler-rescaled angular normalization, projective loop, transverse G and y.
    top=[-1,-1,1,1,2+(1-sw)*e,1+sw*e,-2-e,-sign*e,2+(sign-1)*e]
    bot=[2,-2,2,-1-(1-sw)*e,-sw*e,3+e,2-e]
    (i,r),(j,t)=slopes(sw,int(k==2))
    top+=[i+r*e,j+t*e+int(k!=0)]
    bot+=[2-e+int(k!=0)]
    assert sp.expand(sum(top)-sum(bot))==-3
    ds=[0,0]+[trunc((-1)**m*sp.zeta(m)*(sum(a**m for a in top)-sum(a**m for a in bot)))for m in range(2,N+1)]
    U=[sp.S.One]
    for m in range(1,N+1):
        U.append(trunc(sum(ds[j]*U[m-j]for j in range(1,m+1))/sp.Integer(m)))
    if k:
        h=hyp(k-1,sw)
        U=[trunc(sum(h[j]*U[m-j]for j in range(m+1)))for m in range(N+1)]
    return [sp.expand(sum((-1)**(m-j)*U[j]for j in range(m+1))/2)for m in range(N+1)]

def collect(ixs):
    T=defaultdict(Q)
    for ix in ixs:
        data=read(target(ix))
        assert data['ix']==ix
        for c,n,k,rows in data['terms']:
            for d,j,v in rows:T[data['sw'],c,n,k,d,j]+=Q(v)
    U=defaultdict(int)
    for (sw,c,n,k,d,j),v in T.items():
        if not v:continue
        assert -N<=j<=0 and 0<=d<=2
        for i,h in enumerate(signatures(sw,k)[:1-j]):
            for u in range(3-d):
                U[c,n,d-2+u,j+i]+=h.coeff(e,u)*sp.Rational(str(v))
    return {k:sp.expand(w)for k,w in sorted(U.items())if sp.expand(w)}

def total(save=False):
    ids=[ix for ix in range(len(geometry()))if target(ix).exists()]
    Z=collect(ids)
    print('filled',len(ids),'missing',sorted(set(range(len(geometry())))-set(ids)),'keys',len(Z),flush=True)
    for d in (-2,-1,0):
        for n in (-2,-1,0):
            print(n,d,[[str(Z.get((i,n,d,j),0))for i in range(7)]for j in range(-5,-2)])
    if save:
        assert len(ids)==len(geometry())==40
        assert sum(len(r)for _,r in geometry())==759
        write(results/f'v20backm2_D{suffix}.json',dict(
             convention='z^3 E, xi=(1-z)/z, unexpanded xi^(3b+b delta)',
             regulator='v_small/v_large'if odd else 'v_2 v_3',
             n_lanes=759,n_groups=len(ids),indices=['color','n','delta','b','coefficient'],
             terms=[[*k,str(v)]for k,v in Z.items()]))
    return Z
if __name__=='__main__':total('save'in sys.argv)
