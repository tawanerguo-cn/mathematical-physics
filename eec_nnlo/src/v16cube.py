"""Full Laurent coefficients by tensor polynomial interpolation of all resolved cubes."""
from v16fan import *
from v16linked import mp,pref
from math import factorial,prod
from flint import fmpz_mat
from fractions import Fraction
@lru_cache(None)
def weights(n,a,s):
    # Chebyshev-Gauss interpolation. Rational singular and log moments
    a=int(a);s=int(s)
    theta=np.pi*(np.arange(n)+.5)/n
    M=np.cos(np.outer(np.arange(n),theta))*2/n
    M[0]/=2
    A=np.zeros((3,n));start=-int(a==0)
    assert a>=0 and (a or s)
    u,v=[0],[1]
    for i in range(n):
        for j in range(3):
            m=j+start
            if m<0:A[j,i]=v[0]/s
            else:A[j,i]=float(sum(Fraction(c*(-s)**m,(a+k)**(m+1))for k,c in enumerate(v) if a+k))
        x=[-2*c for c in v]+[0]
        for j,c in enumerate(v):x[j+1]+=4*c
        for j,c in enumerate(u):x[j]-=c
        if not i:x=[-1,2]
        u,v=v,x
    return A@M
def calculate(info,P,z,n):
    r,V,E,L=info
    X=V[r];a=E[r];s=L[r]
    order=int((a==0).sum())
    assert min(a)>=0
    nodes=(1+np.cos(np.pi*(np.arange(n)+.5)/n))/2
    t=np.ix_(*([nodes]*len(r)))
    F=[]
    for f in P:
        e=np.array([tuple(map(int,m[:-1]))for m,c in f.terms()])@X.T
        c=[int(v)*z**int(m[-1]) for m,v in f.terms()]
        e-=e.min(0)
        assert not min(e.sum(1))
        F.append(sum(v*prod(x**k for k,x in zip(l,t) if k)for v,l in zip(c,e)))
    R,Y,D,K=F
    h=D**2/(R*Y**3*K**3)
    H=np.broadcast_to(h,(n,)*len(t))
    log=np.broadcast_to(np.log(z*(1-z)*D/(R**3*Y**4*K**2)),H.shape)
    data=[H,H*log,H*(log**2/2)][:order+1]
    for j,k in zip(a,s):
        w=weights(n,j,k)
        part=[w[:order+1-m]@v.reshape(n,-1)for m,v in enumerate(data)]
        data=[sum(part[i][m-i] for i in range(m+1)) for m in range(order+1)]
    return np.r_[np.zeros(2-order),np.array(data).ravel()]*abs(int(fmpz_mat(X.tolist()).det()))
def run(n,z):
    mp.dps=30;ext=(5,6)
    P=factors(ext,False);V,B,E,L=geom(ext)
    R=subdiv(V,P)
    W=np.array([calculate((r,V,E,L),P,z,n) for r in R])
    p=np.array(mp.taylor(lambda b:pref(1+b)/mp.beta(1+b,1+b),0,2),float)
    return np.convolve(p,W.sum(0))[:3]
if __name__=='__main__':
    z=.5;ref=np.array(json.load(open(root/'results/v16linked.json'))['points']['0.5']['analytic_b'],float)
    out=[]
    for n in (8,12,16,20):
        a=run(n,z);print(n,a,a-ref,flush=True)
        out.append([n,a.tolist(),(a-ref).tolist()])
    (root/'results/v16cube.json').write_text(json.dumps(out,indent=1)+'\n')
