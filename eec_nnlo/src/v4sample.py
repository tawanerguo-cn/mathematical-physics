"""Importance sampler in the pair rest frame. An independent check of the
positive projective measure, moments and EEC pushforward."""
from scipy.special import gammaincinv,ndtri
from scipy.stats import qmc
import numpy as np
from phase_mom3 import ROOT,mp
from v4moments import terms,angular
from itertools import combinations
import json
def generate(n,h,m,seed):
    r=n-2;b=2*h
    X=qmc.Sobol((r+1)*(1+b)+1,scramble=True,seed=seed).random_base2(m).T
    G=gammaincinv(h,X[:r+1]);v=G[1:]/G[0]
    C=ndtri(X[r+1:-1]).reshape(r+1,b,-1)
    Y=(C[1:]/np.sqrt(v[:,None,:])+C[:1])/np.sqrt(2*gammaincinv(2*h,X[-1]))
    s={(0,1):np.ones(2**m)}
    for i in range(r):
        s[0,i+2]=v[i]*(Y[i]**2).sum(axis=0);s[1,i+2]=v[i]
    for i,j in combinations(range(r),2):
        s[i+2,j+2]=v[i]*v[j]*((Y[i]-Y[j])**2).sum(axis=0)
    S=sum(s.values())
    a={k:w/S for k,w in s.items()}
    x=[sum(u for ij,u in a.items() if i in ij) for i in range(n)]
    return a,x,a[0,1]/(x[0]*x[1])
def vol(n,h):
    return mp.gamma(2*h)**(n-1)*mp.gamma(h)/(mp.gamma(n*h)*mp.gamma((n-1)*h))
def exact(n,h,k):
    # n4: the second extracted bubble tensor, for PP, eps -> 0.
    # n5: the s12*s34 double monomial, PP, h=2.
    u=2*h+2
    v=(n-3)*h+(n==5)
    v2=u+v-2*(n==4)
    a=mp.beta(u,v)*mp.beta(u,v2)/(2*mp.beta(h,h))
    if n==5:a*=mp.beta(2*h,h)/3
    # Gauss summation or 3F2 in the convergent half-plane.
    return a*mp.beta(h+1+k,h+1)*mp.hyp3f2(u,u,h+1+k,u+v2,2*h+2+k,1)
def run(n,h,m=16,R=16):
    mp.dps=34
    Ks=(1,2,5,8)
    ref=[mp.one,mp.mpf(2)/(n*(n-1)),2*h*h/(n*h*((n-1)*h))]
    ref+= [exact(n,h,k)/vol(n,h) for k in Ks]
    runs=[]
    for i in range(R):
        a,x,z=generate(n,h,m,139382+n*411+i)
        y=a[0,1]*(a[2,3] if n==5 else 1/(1-x[1])**2)
        obs=[np.mean(sum(x)/2),np.mean(a[0,1]),np.mean(a[2,3])]
        obs.extend(np.mean(y*x[0]*x[1]/2*z**k*(1-z)) for k in Ks)
        runs.append(obs)
    avg=np.mean(runs,axis=0);err=np.std(runs,axis=0,ddof=1)/np.sqrt(R)
    pulls=(avg[1:]-np.array(list(map(float,ref[1:]))))/err[1:]
    print(n,h,'pull',pulls,flush=True)
    return dict(n=n,h=h,R=R,m=m,ks=Ks,ref_unit=list(map(str,ref)),samples=runs,means=list(avg),SE=list(err),pulls=list(pulls))
if __name__=='__main__':
    from itertools import islice
    t=next(islice(terms('RVq','Fff'),1,None))
    assert t.E==(0,0,0,1,0) and t.num==(1,0,0,0,0,2) and t.ext==(12,12,12,13,13)
    out=dict(RVq_term=str(t),units='per unit volume. columns 1,s12,s34, M1-M2,M2-M3,M5-M6,M8-M9. n4 uses the epsilon^0 term only. n5 pure monomial.',
        results=[run(4,1),run(5,2)])
    (ROOT/'results/v4sample.json').write_text(json.dumps(out,indent=1)+'\n')
