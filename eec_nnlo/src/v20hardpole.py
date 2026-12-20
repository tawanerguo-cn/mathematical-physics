"""Born dz poles of the open EEC at a^3. b=-epsilon.

All output jet arrays are color first, then b^-4,...,b^-1. The two real
cuts use independent three-parton operators and share a four-body insertion.
The two-loop three-parton cut includes its own coupling renormalization.
"""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from numbers import Integral
import gzip
import json
from flint import arb,acb,ctx
from mpmath import mp
import numpy as np
from v20hard import _private

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
GPL=RES/'v20hardpole_gpl.json.gz'
COLORS=('FFF','FFA','FAA','FFf','FAf','Fff','S')
POWERS=(-4,-3,-2,-1)
CUTS=('RR','RV','UV','VV')
NF5=('64/27','16/3','12','40/9','10','25/3','40/99')

def read(tag):
    return json.loads((RES/(tag+'.json')).read_text(encoding='utf8'))

@lru_cache(None)
def _archive():
    with gzip.open(GPL,'rt',encoding='utf8')as f:
        data=json.load(f)
    for path,hash0 in data['sources'].items():
        if sha256((RES/path).read_bytes()).hexdigest()!=hash0:
            raise ValueError('changed input '+path+'; rebuild with v20hardpole_build.py')
    assert tuple(data['powers'])==POWERS and tuple(data['colors'])==COLORS[:-1]
    assert len({tuple(r[:3])for r in data['rows']})==len(data['rows'])==34
    # Only the operator module of the GPL interpreter is needed.
    data['bases']={'operator':data['operator']}
    data['operators']=data['rows']
    data['rows']=[['operator',n,c,x]for kind,n,c,x in data['operators']]
    return data

_engine=_private('v20vv')
_engine.archive=_archive

def _three(z,N):
    data=_archive()
    u=z.sqrt()/(1+(1-z).sqrt())
    T=(1+u*u)/2
    s=(u*u,1-T,1-T)
    r=1/z
    q=(r-1).sqrt()
    poles=[acb(0),acb(1),acb(r),acb(1,q),acb(1,-q)]
    edges,words=_engine._plans()
    gp=_engine._gpl(words,poles,T,N,True)
    rational=_engine._rational(u)
    pi2,z3=arb.pi()**2,arb(3).zeta()
    logs=[x.log() for x in s]
    for i,j in data['ratios']:
        den=s[j] if j<3 else s[(i+1)%3]*s[(i+2)%3]
        x=-s[i]/den
        logs.extend(x.polylog(k) for k in range(1,5))
    def term(w):
        a=arb(1)
        for i in w:a*=logs[i]
        return a
    boundary=[term(w) for w in data['operator']['basis']]
    @lru_cache(None)
    def primitive(i,w):
        return gp[w]*boundary[i]-sum(c*primitive(j,(k,)+w)for j,k,c in edges['operator'][i])
    out={kind:np.full((7,4),arb(0),dtype=object)for kind in ('rr3','rv3')}
    for kind,n,col,records in data['operators']:
        t=arb(0)
        for a,row in enumerate(records):
            for i,k,l,j in row:
                v=primitive(i,(a,))if a else boundary[i]
                x=rational[j]*v
                if a<3:assert x.imag.contains(0)
                t+=(2 if a==3 else 1)*x.real*pi2**k*z3**l
        out[kind][COLORS.index(col),n+4]=t
    primitive.cache_clear()
    return out

def three(z,digits=23,balls=False):
    """Two integrated three-parton subtraction operators only."""
    if not isinstance(digits,Integral) or digits<1:raise ValueError('positive digits required')
    x=str(z)
    with ctx.workdps(max(32,len(x)+20)):
        v=arb(x)
        if not 0<v<1:raise ValueError('open angle required')
        guard=max(1,int(float(-min(v,1-v).log()/arb(10).log()))+1)
    for extra in (0,24,60):
        dps=digits+20+6*guard+extra
        with ctx.workdps(dps):
            a=_three(arb(x),int(3.322*dps)+1)
            if all(v.is_finite() and v.rad()<arb(10)**(-digits)for m in a.values()for v in m.flat):
                if balls:return a
                with mp.workdps(dps):
                    return {k:np.array([[mp.mpf(v.mid())for v in row]for row in m],dtype=object)
                            for k,m in a.items()}
    raise ArithmeticError('GPL accuracy not met')

def empty():
    return np.full((7,4),mp.zero,dtype=object)

def matrices(W,B4,old=False):
    """g1 W/b^2 and k d_i insertions. W rows omit Fff, B4 rows G_F,G_A,D_q,E_0.

    W starts at b^-2, needs through b^1. B4 starts at b^-2, needs through b^0.
    Function arguments must be numeric, e.g. mp.mpf arrays.
    """
    Z,V=mp.zeta(2),mp.zeta(3)
    a=1 if not old else -1
    gamma=[1,0,a*Z/2,-a*V/3]
    G=empty()
    for i,j in enumerate([0,1,2,3,4,6]):
        for n in range(4):
            G[j,n]=mp.fsum(W[i,k]*gamma[n-k]for k in range(n+1))
    # Only B4 poles contribute to the difference of the two collinear insertions.
    first=[-3,-mp.mpf(11)/3,mp.mpf(4)/3]
    if old:
        rates=[first,[7-4*Z,mp.mpf(67)/9-4*Z,-mp.mpf(20)/9],
               [8*V+9*Z/2-14,8*V+11*Z/2-mp.mpf(404)/27,mp.mpf(112)/27-2*Z]]
    else:
        rates=[first,[13-12*Z,mp.mpf(134)/9-12*Z,-mp.mpf(46)/9],
               [112*V/3+27*Z/2-52,112*V/3+33*Z/2-mp.mpf(1616)/27,mp.mpf(562)/27-6*Z]]
    C,U=empty(),empty()
    for j in range(3):
        g,h,d,e=B4[:4,j]
        ff,fa=g+e,h-e/2
        U[:,j+1]=[mp.zero,11*ff/3,11*fa/3,-4*ff/3,(11*d-4*fa)/3,-4*d/3,mp.zero]
        for k,(q,w,p) in enumerate(rates[:3-j]):
            C[:,1+j+k]+=[q*(g+2*e),w*g+q*(h-e),w*h,p*g+2*q*d,p*h,mp.zero,mp.zero]
    return G,C,U

def assemble(W,B4,projected,VV):
    """Assemble poles without solving for any one cut by total cancellation."""
    W=W.copy()
    W[5,:3]=mp.zero  # Cross-line charge difference, first nonzero b^1.
    W[3:5,0]=mp.zero # A soft quark pair has no four-body double pole.
    G,C,U=matrices(W,B4)
    I=G+C
    return dict(RR=projected['rr3']+I,RV=projected['rv3']-I-U,UV=U,VV=VV)

def numeric(x):
    return np.array([[mp.mpf(str(w))for w in row]for row in x],dtype=object)

def nf5(q):
    return [mp.fsum(mp.mpf(w)*x for x,w in zip(row,NF5,strict=True))for row in q.T]

def evaluate(z):
    """Published nine open angles, as mp.mpf matrices. Truncations in W and B4
    are not certified. For a new angle call three() and assemble() with newly
    generated GPL rows from v20fourw and v20four_uv.
    """
    points=read('v20hardpole')['points']
    with mp.workdps(40):
        key=next((s for s in points if mp.mpf(s)==mp.mpf(str(z))),None)
        if key is None:raise ValueError('angle not in the nine-point table')
        return {k:numeric(points[key]['cuts'][k])for k in CUTS}
