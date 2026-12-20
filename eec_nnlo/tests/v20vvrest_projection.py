"""Direct numerical check of the separate rv3 and rr3 finite projection.

No GPL reduction, no graph cancellation. Reuse the *local* differential
factorisation rows of v20virt. Re-expand h=H/T3 before multiplying by T3.
The alternative antenna_h0 is used at weight two.
"""
import json
from functools import lru_cache
import sympy as sp
from mpmath import mp
import numpy as np
import ibp_vv
from v20vvrest import RES,saved,fmt,COLORS
from v20hard_build import SYMBOLS,entries
@lru_cache(None)
def local():
    terms=entries()
    rows=[x.as_expr()for k in ('rv3','rr3')for row in terms[k]for x in row]
    return sp.lambdify(SYMBOLS,rows,'mpmath',cse=True)

def direct(z,n):
    z=mp.mpf(str(z))
    Z=[mp.zeta(k)for k in (2,3,4)]
    f=local()
    out=np.full((2,5,6),mp.zero,dtype=object)
    for i in range(-4*n,4*n+1):
        a=mp.mpf(i)/n
        r=mp.exp(-mp.pi*mp.sinh(a))
        t,u=1/(1+r),r/(1+r)
        den=u+(1-z)*t
        q=u/den
        weight=mp.pi*mp.cosh(a)/n*t*u*(t*q)**2/(2*den)
        p,c=(1-z)*t/den,z*t*q
        for y,w,count in ((p,c,1),(c,p,2)):
            logs=list(map(mp.log,(y,u,w)))
            v0=y/u+u/y+2*w/(y*u)
            v1=y/u+u/y+2
            hF,hA=ibp_vv.hard(y,u,w,check=False,second=True)
            h0=np.asarray(ibp_vv.antenna_h0(y,u,w),dtype=object)/v0
            h1=(-np.array([hF[1],hA[1]],dtype=object)-v1*h0)/v0
            h2=(np.array([hF[2],hA[2]],dtype=object)-v1*h1)/v0
            density=np.asarray(f(*logs,*Z,*h0,*h1,*h2),dtype=object).reshape(2,5,6)
            M=[mp.one]
            lg=[0,sum(logs),-Z[0],Z[1],-Z[2]]
            for j in range(1,5):
                M.append(mp.fsum(lg[r]*M[j-r]for r in range(1,j+1))/j)
            for j in range(5):
                T=M[j]*v0+(M[j-1]*v1 if j else 0)
                out[:,j:,:]+=density[:,:5-j,:]*(count*weight*T)
    return out.transpose(0,2,1)
def maximum(x):return max(abs(x).flat)
def check(z,n,m):
    ref=saved(z)
    w=direct(z,n);v=direct(z,m)
    pairs={}
    for k,a,b in zip(('rv3','rr3'),w,v):
        c=ref[k][:6]
        pairs[k]=dict(direct=fmt(b,29),low_minus_high_abs=fmt(maximum(a-b),9),
            direct_minus_GPL_abs=fmt(maximum(b-c),9),direct_minus_GPL_b0_abs=fmt(maximum((b-c)[:,4]),9))
        print(z,k,pairs[k]['low_minus_high_abs'],pairs[k]['direct_minus_GPL_abs'],flush=True)
        assert maximum(b-c)<mp.mpf('5.e-10')
    return dict(n=[n,m],values=pairs)
if __name__=='__main__':
    mp.dps=48
    result=dict(scope='Test only, direct 3-body integral with ibp_vv.hard plus antenna_h0. Shares local v20virt rows. Through b^0. No W, UV, RR/VV closure or H4.',
        colors=COLORS[:6],powers=list(range(-4,1)),points={'0.5':check('0.5',9,14)})
    (RES/'v20vvrest_projection.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
