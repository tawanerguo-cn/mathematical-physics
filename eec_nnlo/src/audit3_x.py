"""Finite parts of the X forward-minus-back contact coefficients.
The finite cutoff entries are computed directly. They require a separate cutoff study.
"""
import json,math,time,sys
import numpy as np
from scipy.special import roots_legendre
import mpmath as mp
import nlo,exch
from audit3_lp import D,read
def calc(args):
    n,p,scale=args
    with mp.workdps(38):
        def lps(k):
            q=read('exch_'+k)['decimal']
            return np.array([float(q['b']),float(q['c'])])
        db,dc=lps('back')-lps('small')
        def ct(t):
            return np.array([db*t,dc*t-(2/3)*db*t*t])
        # prefactor S = integral(2z-1)X(z) on the open interval, both sides regularized.
        lower=np.log(2.)
        res=np.r_[-ct(lower),-db*lower]
        cuts=[]
        now=time.time()
        for dec,N in [(3,14),(5,7),(6,4),(7,4),(8,4)]:
            N+=scale
            upper=dec*np.log(10.)
            t,w=roots_legendre(N)
            t=(upper+lower)/2+t*(upper-lower)/2
            w*=.5*(upper-lower)
            u=[mp.exp(-mp.mpf(float(x))) for x in t]
            z=[mp.nstr(y,28) for a in u for y in (a,1-a)]
            raw=exch.points(z,n,p)
            f=lambda x:np.array([float(raw[x][k]) for k in ['B','C','B_exact']])
            tmp=np.array([(1-2*float(u[j]))*float(u[j])*(f(z[2*j+1])-f(z[2*j])) for j in range(N)])
            ct1=ct(upper)-ct(lower)
            part=w@tmp-np.r_[ct1,ct1[0]]
            res+=part
            pull=np.abs(tmp[:,0]-tmp[:,2]).max()
            cuts.append(dict(delta=10.**-dec,t_lo=lower,t_hi=upper,n=N,part=part.tolist(),total=res.tolist(),B_maxdiff=pull,
                points=[dict(z=a,B=str(raw[a]['B']),X=str(raw[a]['C']),B_exact=str(raw[a]['B_exact'])) for a in z]))
            lower=upper
            print(n,p,dec,'elapsed',round(time.time()-now,2),'FP',res,'part',part,'NLO err max',pull,flush=True)
    out=dict(order=['B_X','C_X','B_X_exact_GL'],n=n,p=p,scale=scale,cuts=cuts)
    (D/('audit3_x_%d_%d.json'%(n,p))).write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':
    for arg in [(24,5,0),(36,6,1),(48,6,2)]:calc(arg)
