"""Unregulated PP at D=10, 55 cut pairs. Direct invariant QMC, reduced Euler and Mellin."""
import cdrq5 as q
import cdr_decay_mb as mb
from cdr_phase import ROOT,mp,rat
from scipy.special import roots_jacobi,betaincinv,beta
from scipy.stats import qmc
from math import prod
import numpy as np,json
from ibp_pp import pp
from functools import lru_cache
def jac(n,x,y):
    u,w=roots_jacobi(n,y-1,x-1)
    return (u+1)/2,w*2**(1-x-y)
def direct(z,n=96,h=4):
    D=2*h+2
    u=2*h+2;c=2*h-3
    x,wx=jac(n,u,u+c+1);x=x[:,None]
    v,wv=jac(n,u,1+c)
    y=(1-x)*v/(1-z*x)
    m=(1-x)*(1-v);U=1-y;V=1-x
    H=(2*(D-2)**2*(1-z)*(U**-2+V**-2)+8*(D-2)*z*(1+m)/U/V+4*(D-2)*(D-4)*(1-z)/U/V)
    I=wx@(H*(1-z*x)**-u)@wv
    return I*np.array([float(a) for a in mb.ratio(mp.mpf(h))])
def face(u,dim):
    return 2*betaincinv((dim-1)/2,(dim-1)/2,u)-1
def cosines(X,h):
    # Dot products of two fixed perpendicular unit vectors with a uniform orthonormal 2-frame.
    dim=2*h+1
    x=face(X[0],dim);y=np.sqrt(1-x*x)*face(X[1],dim-1)
    t=face(X[2],dim-1);s=np.sqrt(1-t*t)*face(X[3],dim-2)
    return x,y,np.sqrt(1-x*x)*t,(-x*y*t+np.sqrt(np.maximum(0,1-x*x-y*y))*s)/np.sqrt(1-x*x)
def sample(z,X,h=4):
    u=2*h+1;c=2*h-3
    x=betaincinv(u,u+c+1,X[0]);v=betaincinv(u,1+c,X[1])
    y=(1-x)*v/(1-z*x);m=(1-x)*(1-v);g=z*x*y
    A=x-g;B=y-g
    a=betaincinv(h-1,2*h-2,X[2]);b=(1-a)*betaincinv(h-1,h-1,X[3]);k=1-a-b
    # x3'=a+b, x4'=a+k; cos(34)=1-2a/(x3'x4')
    L=1-2*g*m/(A*B);ls=np.sqrt(np.maximum(0,1-L*L))
    R=1-2*a/((a+b)*(a+k));rs=np.sqrt(np.maximum(0,1-R*R))
    p,r,q0,s=cosines(X[4:],h)
    P=p*L+r*ls;Q=q0*L+s*ls
    i=A*(a+b)*(1-p)/2;j=A*(a+k)*(1-p*R-q0*rs)/2
    l=B*(a+b)*(1-P)/2;n=B*(a+k)*(1-P*R-Q*rs)/2
    S=[g,i,j,A-i-j,l,n,B-l-n,a*m,b*m,k*m]
    wt=(beta(u,u+c+1)*beta(u,c+1)*(1-z*x)**-u*m*m*a*b*k*(3*h-1)*(3*h-2)*(3*h-3)/(h-1)**3)
    return S,wt
@lru_cache(None)
def numer(D):
    # Retain precisely the 55 pairs with both sides in SL,SR,T.
    sel=[r for r in q.load()['pairs'] if r[0]>=6 and r[1]>=6]
    assert len(sel)==55 and all(r[5].count(28)==2 for r in sel)
    return [(l,d,np.array([[i for i,v in enumerate(e) for k in range(v)] for e in t.monoms()],int),np.array([float(rat(c)) for c in t.coeffs()])*D**r/4)
            for d,r,l,t in q.blocks() if d.count(28)==2]
@lru_cache(None)
def table(D):
    s=[{} for i in range(2)]
    for l,d,m,cs in numer(D):
        for e,a in zip(m,cs):
            t=s[l].setdefault(d,{})
            t[tuple(e)]=t.get(tuple(e),0)+a
    return s
def raw(S,D):
    @lru_cache(None)
    def propagator(mask):
        return 1/sum(s for (i,j),s in zip(q.PAIRS,S) if (mask>>i)&1 and (mask>>j)&1)
    @lru_cache(None)
    def term(e):return prod(S[i] for i in e)
    return np.array([sum(prod(propagator(i) for i in d)*sum(c*term(e) for e,c in t.items() if c)
                         for d,t in di.items()) for di in table(D)])
def run(m=13,n=16):
    mp.dps=40
    zs=list(map(mp.mpf,['0.1','0.5','0.9']))
    out=[]
    for zz,y in zip(zs,mb.integrals(mp.mpf(4),zs)):
        z=float(zz)
        E=direct(z);ref=np.array([float(y*b) for b in mb.ratio(mp.mpf(4))])
        assert np.max(abs(E/ref-1))<1.e-10
        arr=[]
        for seed in range(n):
            S,w=sample(z,qmc.Sobol(8,seed=119001+seed).random_base2(m).T)
            arr.append((raw(S,10)*w).mean(axis=1))
        val=np.mean(arr,axis=0);se=np.std(arr,axis=0,ddof=1)/np.sqrt(n)
        print('MB',ref,'Euler',E/ref-1,'raw',val,se,(val-ref)/se,flush=True)
        out.append(dict(z=z,MB=ref.tolist(),Euler=E.tolist(),mean=val.tolist(),se=se.tolist(),pull=((val-ref)/se).tolist(),raw=np.array(arr).tolist()))
    x=json.loads((ROOT/'results/cdr_decay_pp.json').read_text())
    err=max(abs(mp.mpf(t['laurent'][0])-pp(t['z'])[0]*(-2 if t['label']=='FFf' else 1)/3) for t in x['points'])
    print('pole max abs',err)
    assert err<mp.mpf('1e-16')
    (ROOT/'results/cdr_decay_check.json').write_text(json.dumps(dict(units='D=10 BEFORE pref(h,z)',seed=119001,power=m,repeats=n,points=out,pole=float(err)),indent=2)+'\n')
if __name__=='__main__':run()
