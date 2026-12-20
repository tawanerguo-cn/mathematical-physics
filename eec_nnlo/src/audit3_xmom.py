"""Cutoff and grid study of the X zeroth and first regularized moment.
The pointwise coefficient of B_exact-B_num is an analytic add-subtract
identity; retain the original quadrature alongside it.
"""
import numpy as np
from scipy.special import roots_legendre
from audit3_lp import D,read
import csv,json
def data(n,p):
    d=read('audit3_x_%d_%d'%(n,p))
    def side(key):
        x=read('exch_'+key)['decimal']
        return float(x['b']),float(x['c'])
    b0,c0=side('small')
    b1,c1=side('back')
    def counter(t):
        b=np.array([b0+b1,b1])
        c=np.array([c0+c1,c1])
        x=c*t-2*b*t*t/3
        return np.array([b*t,b*t,x,x])
    res=-counter(np.log(2.))
    out=[]
    for cut in d['cuts']:
        a,b=cut['t_lo'],cut['t_hi']
        x,w=roots_legendre(cut['n']);t=.5*(a+b)+x*(b-a)/2
        u=np.exp(-t)
        w*=u*(b-a)/2
        tmp=np.array([[float(row[k]) for k in ['B','B_exact','X']] for row in cut['points']])
        tmp=tmp.reshape(-1,2,3)
        err=(tmp[:,:,1]-tmp[:,:,0])*(-t[:,None]-5/3)*(4/3)
        f=np.concatenate([tmp,(tmp[:,:,2]+err)[:,:,None]],axis=2)
        pair=np.stack([f[:,0]+f[:,1],u[:,None]*f[:,0]+(1-u[:,None])*f[:,1]],axis=2)
        res+=np.einsum('i,ijk->jk',w,pair)-counter(b)+counter(a)
        dif=2*res[:,1]-res[:,0]
        assert np.max(abs(dif[[0,2,1]]-cut['total']))<2e-11
        for i,k in enumerate(['B','Bexact','X','Ximproved']):
            out.append(dict(n=n,p=p,delta=cut['delta'],kernel=k,I0=res[i,0],I1=res[i,1],difference=dif[i]))
    return out
if __name__=='__main__':
    rows=[]
    for n,p in [(24,5),(36,6),(48,6)]:
        result=data(n,p)
        for row in result:
            if row['kernel']=='Ximproved':print(row)
        rows+=result
    with (D/'audit3_xmom.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
