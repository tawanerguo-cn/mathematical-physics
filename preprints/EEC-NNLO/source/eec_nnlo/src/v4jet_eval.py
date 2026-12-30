"""Independent PP RR decay projection. Direct Mellin-Barnes and D=10 checks."""
import cdr_decay_check as chk
import cdr_decay_mb as mb
import v4jet as jet
from phase_mom3 import ROOT,mp,rat
from functools import lru_cache
from math import prod
from scipy.stats import qmc
import numpy as np,json,time
def ratio(h):
    return (6*h**5-29*h**4+12*h**3-h**2+22*h-8)/((h-2)*(h-1)**2*(2*h+1))
def transfer(h):
    return (mp.exp(mp.euler*(1-h))*mp.gamma(h)/mp.gamma(2*h)*mp.beta(2*h,h)*(2*h+1)/(8*h))
def laurent(zs,n,step,cut,dps):
    with mp.workdps(dps):
        z=list(map(mp.mpf,zs));r=mp.mpf(1)/64
        v=[[mp.zero]*4 for a in z]
        for k in range(n//2+1):
            e=r*mp.expjpi(mp.mpf(2*k)/n)
            if k==n//2:e=-r
            h=1-e
            for arr,U,s in zip(v,mb.integrals(h,z,step,cut),z):
                x=U*mb.pref(h,s)*ratio(h)
                for j in range(4):arr[j]+=mp.re(x*e**(3-j))*(1 if k in (0,n//2) else 2)/n
        return v
@lru_cache(None)
def table(D):
    ret=[{},{}]
    for (tag,i,d,r),W in jet.select()[0].items():
        if i!=2:continue
        t=ret[int(tag=='ghost')].setdefault(d,{})
        for e,c in W.terms():
            u=tuple(j for j,v in enumerate(e) for k in range(v))
            t[u]=t.get(u,0)+float(rat(c))*D**r/16
    return ret
def raw(S,D):
    @lru_cache(None)
    def prop(m):return 1/sum(s for (i,j),s in zip(chk.q.PAIRS,S) if m>>i&1 and m>>j&1)
    @lru_cache(None)
    def term(e):return prod(S[i] for i in e)
    return np.array([sum(prod(prop(i) for i in d)*sum(c*term(e) for e,c in t.items() if c)
                         for d,t in di.items()) for di in table(D)])
def direct():
    # No Mellin or Dirichlet angular reduction in the Sobol path.
    out=[]
    U=jet.spec_g(jet.select()[0])
    for z in (.1,.5,.9):
        h=4
        g=chk.direct(z,96,h)[0]/float(mb.ratio(h)[0])
        ref=[g*sum(float(v.subs(jet.h,h)) for k,v in U.items() if k[0]==tag) for tag in ('raw','ghost')]
        mb0=mb.integrals(mp.mpf(h),[mp.mpf(z)],24,23)[0]*ratio(mp.mpf(h))
        assert abs(float(mb0)/sum(ref)-1)<5.e-12
        vals=[]
        for seed in range(16):
            X=qmc.Sobol(8,scramble=True,seed=41103+seed).random_base2(13).T
            S,w=chk.sample(z,X,h)
            vals.append((raw(S,10)*w).mean(axis=1))
        val=np.mean(vals,axis=0);err=np.std(vals,axis=0,ddof=1)/4
        out.append(dict(z=z,expected=ref,Mellin_sum=float(mb0),mean=list(val),se=list(err),pull=list((val-ref)/err)))
        print(out[-1],flush=True)
    return out
def main():
    mp.dps=48
    t=time.time()
    d=direct()
    print('direct',time.time()-t,flush=True)
    zs=(ROOT/'data/nine_z.txt').read_text().split()
    runs=[[18,13,11,34],[30,21,15,48]]
    res=[]
    for z,a,b in zip(zs,laurent(zs,*runs[0]),laurent(zs,*runs[1])):
        from ibp_pp import pp
        err=max(abs(x-y)/(1+abs(y)) for x,y in zip(a,b))
        print(z,mp.nstr(b,17),mp.nstr(err,6),flush=True)
        res.append(dict(z=z,laurent=[mp.nstr(x,25) for x in b],change=float(err)))
    (ROOT/'results/v4jet_pp.json').write_text(json.dumps(dict(
     scope='PP FAA, m345 on both sides, bare RR. Covariant gluons plus ghost cut. Do not sum with full RR.',
     powers=[-3,-2,-1,0],D10_direct=d,points=res,Mellin_settings=runs),indent=2)+'\n')
    print('time',time.time()-t)
if __name__=='__main__':main()
