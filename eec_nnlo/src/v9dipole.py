"""Born-normalized angular image of the two-soft homogeneous extension.
Not to be added to the antenna result. See derivations/v9soft.md.
"""
from mpmath import mp
from v7energy import root,json
from functools import lru_cache
from itertools import combinations
import sys
names=('FFF','FFA','FAA','FFf','FAf')
P=[(1,-1,-1),(0,1,-1),(0,-1,1),(0,0,0)]
def angular(a,series=False):
    h=1+a
    if series:
        U=mp.zeta(2)-5*a*mp.zeta(3)+mp.mpf('15.5')*a*a*mp.zeta(4)
        Z=(1+2*a)/h*(1-a*a*U)
    else:Z=mp.hyper([1,1,a],[1+a,2+2*a],1)
    K=(1+2*a)/a
    B=2*K*h/a*Z
    return B+K*(h/(2*h+1)-4),2*h*K/(2*h+1),2*(B-K*K)
def cdr(e):
    return mp.exp(mp.euler*e)*mp.gamma(1-e)/mp.gamma(2-2*e)
def projection(z,e):
    # H=sqqbar, A=sqg, B=sqbg. exponents extra (H A B)^(-eps*index).
    h=1-e
    pref=cdr(e)*(z*(1-z))**(-e)/(2*mp.beta(h,h))
    @lru_cache(None)
    def I(i,j,k):
        a=2*h+i+j+1;b=2*h+i+k+1;d=2*h+1+i+j
        return z**i*(1-z)**j*mp.beta(a,b)*mp.hyp2f1(d,a,a+b,z)
    @lru_cache(None)
    def moment(idx):
        terms={}
        for base,coef in zip(P,[2,h,h,-2*e]):
            u=tuple(x-e*y for x,y in zip(base,idx))
            for l in range(3):
                q=u[l:]+u[:l]
                terms[q]=terms.get(q,0)+coef
        return pref*mp.fsum(w*I(*q) for q,w in terms.items() if w)
    return moment
def model(z,e,eta=1,series=True):
    m=projection(z,e)
    c=cdr(e)**2*eta**(-4*e)
    B=mp.beta(1-e,1-e)
    H=m((2,0,0)); A=m((0,2,0))
    D=m((1,1,0)); F=m((0,1,1))
    gg,qq,so=angular(-e,series)
    # Coefficients of eps^4 times each term. Factor 1/2 for identical gluons.
    gg*=e**2/8;qq*=e**2/4
    ind=[2*H,4*D-2*H,A+F+H/2-2*D,0,0]
    corr=[0,2*H*gg,(2*A-H)*gg,2*H*qq,(2*A-H)*qq]
    return [a*c/B**2 for a in ind],[a*c for a in corr]
def project(z,n,r):
    # Only derivatives through e^4 used. Higher analytic terms in angular() not needed.
    v=[[[mp.zero for _ in range(5)] for _ in names] for _ in range(2)]
    for j in range(n//2+1):
        w=mp.expjpi(mp.mpf(2*j)/n)
        x=model(z,r*w)
        for m,row in enumerate(x):
            for i,y in enumerate(row):
                for k in range(5):
                    v[m][i][k]+=mp.re(y*w**(-k))*(1 if j in (0,n//2) else 2)/(n*r**k)
    return v
def solve(s):
    mp.dps=44;z=mp.mpf(s)
    a=project(z,20,mp.mpf('.015'));b=project(z,26,mp.mpf('.023'))
    err=max(abs(x-y)/(1+abs(y)) for l,r in zip(a,b) for u,v in zip(l,r) for x,y in zip(u,v))
    print(s,mp.nstr(err,5),flush=True)
    assert err<mp.mpf('1e-19')
    def fmt(row):return {c:[mp.nstr(q,26) for q in r] for c,r in zip(names,row)}
    return s,dict(independent=fmt(b[0]),connected=fmt(b[1]),total=fmt([[x+y for x,y in zip(u,v)] for u,v in zip(*b)]),change=mp.nstr(err,8))
if __name__=='__main__':
    from multiprocessing import Pool
    zs=['0.01','0.05','0.10','0.25','0.50','0.75','0.90','0.95','0.99']
    with Pool(2) as pool:points=dict(pool.map(solve,zs))
    (root/'results/v9dipole.json').write_text(json.dumps(dict(eta=1,powers=list(range(-4,1)),points=points,
         status='double soft extension only, no hard-collinear complement or global matching'),indent=1)+'\n')
