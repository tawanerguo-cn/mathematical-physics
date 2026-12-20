"""Direct x quadrature of the bare pair coefficient, without shuffles or MZVs.

All GPLs are evaluated via Taylor-log series on the shorter half of the
unit interval. Connection constants come from triangular transport at 1/2.
The check shares the imported amplitudes and Clifford decomposition.
"""
import itertools
import json
from functools import lru_cache
from math import factorial,pi
from pathlib import Path
import numpy as np
from mpmath import mp
from endpoints import _read,CF,CA,F

ROOT=Path(__file__).resolve().parents[1]
COLORS=[(1,1,0),(1,2,0),(1,3,0),(1,1,1),(1,3,1)]
def words():
    return [w for n in range(6) for w in itertools.product((0,1),repeat=n)]

@lru_cache(None)
def taylor(w):
    a=np.zeros((6,102)) # log power and ordinary power
    if not any(w):a[len(w),0]=1/factorial(len(w));return a
    b=taylor(w[1:])
    if w[0]:a[:,1:]=-np.cumsum(b[:,:-1],axis=1)
    else:a[:,1:]=b[:,1:]
    n=np.arange(1,a.shape[1])
    for k in reversed(range(5)):
        a[k,1:]=(a[k,1:]-(k+1)*a[k+1,1:])/n
    return a

def direct_g(s):
    out={}
    for w in words():
        coeff=taylor(w)
        pol=np.polynomial.polynomial.polyval(s,coeff.T)
        out[w]=np.polynomial.polynomial.polyval(np.log(s),pol,tensor=False)
    return out

def gpl(d):
    mid=direct_g(np.array([0.5]))
    left=direct_g(d)
    c={}
    out={}
    for w in words():
        def shifts(table):
            return sum(table[tuple(1-i for i in w[:j])]*c[w[j:]] for j in range(1,len(w)+1))
        c[w]=mid[w]-shifts(mid)
        out[w]=np.concatenate([left[w],np.broadcast_to(c[w]+shifts(left),d.shape)])
    return out

def nodes(n):
    t,w=np.polynomial.legendre.leggauss(n)
    u=(1+t)/2
    d=u**8/2
    w=2*u**7*w
    return d,np.r_[d,1-d],np.r_[w,w],np.tile(np.log(d)+np.log1p(-d),2)

def check(n):
    d,x,weights,logprod=nodes(n)
    g=gpl(d)
    raw=json.loads((ROOT/'data/v20end_input.json').read_text(encoding='utf-8'))
    series={}
    for loop in (1,2):
        # b- includes x already. Remaining x^-1 multiplies a vanishing GPL.
        for i,col in enumerate(raw['LOOP'+str(loop)]):
            for l,b,f,a,r,p,u,v,w,q in col:
                assert b+i>=0 or (b+i==-1 and 1 in w)
                val=(float(mp.mpf(q))*pi**p*float(mp.zeta(3))**u*float(mp.zeta(5))**v*
                     (1j if p%2 else 1))
                key=(loop,i,l,f,a,r)
                series[key]=series.get(key,0)+val*x**(b+i)*g[tuple(w)]
    # Direct spin decomposition, 2*|A|^2+2*(1-2e)*|B|^2.
    names=['two_tree','one_one']
    ret={label:[] for label in names}
    gamma=[1]
    for i in range(1,6):
        gamma.append(-sum(float(mp.zeta(k))*gamma[i-k] for k in range(2,i+1))/i)
    pref=[sum(gamma[j]*(-4*logprod)**(i-j)/factorial(i-j) for j in range(i+1)) for i in range(6)]
    for cf,ca,ff in COLORS:
        A={(0,0):np.ones_like(x)}
        B={(0,0):x}
        for (loop,i,l,f,a,r),coeff in series.items():
            col=(A,B)[i]
            col[loop,l]=col.get((loop,l),0)+coeff*cf**f*ca**a*ff**r
        for label,(p,q) in zip(names,((2,0),(1,1))):
            cross={k:np.zeros_like(x) for k in range(-4,2)}
            for u,l in A:
                if u!=p:continue
                for v,m in A:
                    if v!=q or l+m>1:continue
                    r=(A[p,l]+B[p,l])*(A[q,m]+B[q,m]).conj()
                    h=(A[p,l]-B[p,l])*(A[q,m]-B[q,m]).conj()
                    cross[l+m]+=(r+h).real/2
                    if l+m<1:cross[l+m+1]-=h.real
            mult=2 if p!=q else 1
            ret[label].append([float(mult*64*cf*np.dot(weights,x*sum(
                pref[k-j]*cross[j] for j in range(-4,k+1)))) for k in range(-4,2)])
    return ret

def verify():
    a=json.loads((ROOT/'results/v20end_pair.json').read_text(encoding='utf-8'))['coefficients']
    low,high=check(36),check(62)
    out={'colors_CF_CA_F':COLORS,'eps_range':[-4,1],'quadrature_n_per_half':[36,62]}
    for name in high:
        ref=np.asarray([[float(_read(a[name][str(i)]).subs({CF:cf,CA:ca,F:ff}).evalf(25))
                         for i in range(-4,2)] for cf,ca,ff in COLORS])
        err=np.abs(np.asarray(high[name])-ref)
        err0=np.abs(np.asarray(low[name])-ref)
        out[name]={'exact_values':ref.tolist(),'direct_quadrature':high[name],
                   'max_abs_error':float(err.max()),
                   'max_scaled_errors':[float((x/(1+np.abs(ref))).max()) for x in (err0,err)]}
        print(name,out[name]['max_scaled_errors'])
        assert out[name]['max_scaled_errors'][-1]<1.e-9
    return out

if __name__=='__main__':
    (ROOT/'results/v20end_check.json').write_text(json.dumps(verify(),indent=2)+'\n',encoding='utf-8')
