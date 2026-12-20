"""Reverse local matching for separate bare RV and RR open-angle spectra.
Color order FFF,FFA,FAA,FFf,FAf,Fff,S. b=-epsilon. No contact terms.
"""
from functools import lru_cache
from hashlib import sha256
import gzip,json
import numpy as np
from mpmath import mp
from v20hard import _private
from v20hardpole import COLORS,RES,read,numeric
FILE=RES/'v20vvrest_gpl.json.gz'
POWERS=(-4,-3,-2,-1,0)

@lru_cache(None)
def _table():
    src=json.loads(gzip.decompress(FILE.read_bytes()))
    assert tuple(src['powers'])==POWERS and tuple(src['colors'])==COLORS[:-1]
    assert len(src['rows'])==len({tuple(r[:3])for r in src['rows']})==45
    for f,h in src['sources'].items():assert sha256((RES/f).read_bytes()).hexdigest()==h
    return src
@lru_cache(None)
def _engine(kind):
    if kind not in ('rv3','rr3'):raise ValueError
    data=_table().copy()
    data['bases']={'operator':data['operator'],'ggg':dict(basis=[],edges=[]),'qqg012':dict(basis=[],edges=[])}
    data['rows']=[['operator',n,c,row]for k,n,c,row in data['rows']if kind==k]
    data['rows']+=[['qqg012',0,c,[]]for c in 'SABCDEF']+[['ggg',0,'ggg',[]]]
    v=_private('v20vv');v.archive=lambda:data
    return v
def three(z,digits=23,balls=False):
    out={}
    for k in ('rv3','rr3'):
        v=_engine(k)
        data=v.enclose(z,digits,details=True)['operator'].T
        if balls:out[k]=data
        else:
            with mp.workdps(digits+18):out[k]=np.array([[mp.mpf(x.mid())for x in row]for row in data],dtype=object)
    return out
def product(*vals):
    h=[mp.one]+[mp.zero]*4
    for a in vals:
        h=[mp.fsum(h[j-k]*a[k]for k in range(min(j+1,len(a))))for j in range(5)]
    return h
def gamma(j,s=1):
    # exp(s log(exp(gamma_E*j*b) Gamma(1+j b)))
    h=[mp.one]
    for n in range(1,5):
        h.append(s*mp.fsum((-j)**r*mp.zeta(r)*h[n-r]for r in range(2,n+1))/n)
    return h
def inverse(a,b):return [mp.mpf(-b)**i/a**(i+1)for i in range(5)]
def rates():
    g=gamma(2)
    B=product(g,g,gamma(4,-1),inverse(1,4))
    q=product(B,[1,mp.mpf('2.5'),mp.mpf('0.5')])
    w=product([0,1,2],inverse(6,8))
    h=product(B,[w[i]+(1,2,0,0,0)[i]for i in range(5)])
    v=product([1,2],inverse(1,1),inverse(3,4))
    p=product(B,[0,1],[int(i==0)-v[i] for i in range(5)])
    return np.array([product(gamma(1,-1),[2*(r[i]-(g[i]if j<2 else 0))for i in range(5)])
                     for j,r in enumerate((q,h,p))],dtype=object)
def empty():return np.full((7,5),mp.zero,dtype=object)
def insertion(W,B4):
    """W columns b^-2..2 and B4 columns b^-2..1, all Born normalized."""
    if W.shape!=(6,5)or B4.shape[0]<4 or B4.shape[1]!=4:raise ValueError('incomplete dimension expansion')
    G,C,U=empty(),empty(),empty()
    W=W.copy();W[5,:3]=mp.zero;W[3:5,0]=mp.zero
    for i,j in enumerate((0,1,2,3,4,6)):G[j]=product(gamma(1),W[i])
    coef=rates()
    for j in range(4):
        g,h,d,e=B4[:4,j]
        ff,fa=g+e,h-e/2
        U[:,j+1]=[mp.zero,11*ff/3,11*fa/3,-4*ff/3,(11*d-4*fa)/3,-4*d/3,mp.zero]
        for k in range(1,5-j):
            q,w,p=coef[:,k]
            C[:,j+k]+=[q*(g+2*e),w*g+q*(h-e),w*h,p*g+2*q*d,p*h,mp.zero,mp.zero]
    return G,C,U

def data(tag,z):
    for x,v in read(tag)['points'].items():
        if x!='C'and mp.mpf(x)==mp.mpf(str(z)):return v
    raise ValueError(f'{tag} has no stored point at {z}')
def offset(z,digits=23,projected=None,W=None,B4=None):
    """Bare RV=RV_offset+H4 in b^0; RR=RR_offset+H5 in b^0.

    For S, H4=B+F only, H5=R_P+G_P. No singlet UV or three-body insertion.
    For new angles supply both W and B4, using the row order in insertion().
    """
    with mp.workdps(max(45,digits+15)):
        W=numeric(data('v20fourw',z)['raw']if W is None else W)
        X=numeric(data('v20four_uv',z)['raw']if B4 is None else B4)
        T=three(z,digits)if projected is None else projected
        G,C,U=insertion(W,X)
        return dict(rv3=T['rv3'],rr3=T['rr3'],g1W=G,collinear=C,I4=G+C,UV=U,
            RV_offset=T['rv3']-G-C-U,RR_offset=T['rr3']+G+C)
def assemble(inputs,H4,H5=None):
    with mp.workdps(max(45,mp.dps)):
        def add(k,y):
            if len(y)!=len(COLORS):raise ValueError('need all seven color components')
            x=inputs[k+'_offset'].copy()
            x[:,4]+=[mp.mpf(str(w))for w in y]
            return x
        out=dict(RV=add('RV',H4))
        if H5 is not None:out['RR']=add('RR',H5)
        return out
def saved(z):
    """Cached offsets for nine z points. Call offset() to regenerate them."""
    with mp.workdps(max(40,mp.dps)):
        return {k:numeric(row)for k,row in data('v20vvrest_offsets',z)['values'].items()}
def evaluate(z,H4=None,*,W=None,B4=None,digits=23):
    """The bare RV Laurent array, colors first, no additional UV.

    With no other arguments use the published finite estimates at .25, .5
    and .75. The two outer points are coarse checks. With supplied H4 use
    any one of the nine offsets, or pass W and B4 to generate a new angle.
    """
    with mp.workdps(max(45,digits+15)):
        if H4 is None:
            if mp.mpf(str(z))==mp.mpf('0.5'):H4=read('v20vvrest_midpoint')['H4']
            else:H4=data('v20vvrest_sides',z)['H4']
        p=saved(z)if W is None and B4 is None else offset(z,digits,W=W,B4=B4)
        return assemble(p,H4)['RV']
def fmt(arr,n=32):
    if isinstance(arr,np.ndarray):return fmt(arr.tolist(),n)
    if isinstance(arr,(list,tuple)):return [fmt(x,n)for x in arr]
    return mp.nstr(arr,n)
if __name__=='__main__':
    mp.dps=45
    a=offset('0.5')
    for k,t in a.items():
        print(k,fmt(t[:,4],12))
    p=numeric(data('v20hardpole','0.5')['cuts']['RV'])
    print('pole gap',float(max(abs(a['RV_offset'][:,:4]-p).flat)))
