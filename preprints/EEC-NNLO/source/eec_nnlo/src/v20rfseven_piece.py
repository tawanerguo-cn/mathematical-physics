"""Bound memory in the scalar Taylor expansion on a ray.

The Taylor operator is linear on input coefficients and does not mix b powers.
Project to row blocks there only and reconstruct the full matrix before IBP.
"""
from v20rfbeam_pack import private,packsplit as standard,horner
from v20rfsplit import strong as original
from v20rayform import Mat
from collections import defaultdict
import os
def full(A,L,R,show):
    if len(L.order)==5 and os.getenv('V20RFSEVEN_HORNER'):
        if show:print('five-axis Horner',len(A),flush=True)
        return horner(A,L,R,show)
    return standard(A,L,R,show)
class View:
    __slots__=('g','i','h')
    def __init__(self,g,i,h):self.g=g;self.i=i;self.h=h
    def nrows(self):return self.h-self.i
    def ncols(self):return self.g.ncols()
    def tolist(self):return self.g.tolist()[self.i:self.h]
class Slice:
    def __init__(self,A,i,h):self.A,self.i,self.h=A,i,h
    def items(self):return ((k,View(g,self.i,self.h))for k,g in self.A.items())
    def values(self):return (View(g,self.i,self.h)for g in self.A.values())
    def __len__(self):return len(self.A)

def packs(A,L,R,show=False):
    m=next(iter(A.values()))
    nr,nc=m.nrows(),m.ncols()
    cells=len(A)*nr*nc
    limit=int(os.environ.get('V20RFSEVEN_PIECE','1500000'))
    if cells<=limit or len(L.order)<4:return full(A,L,R,show)
    step=max(1,limit//(len(A)*nc))
    if show:print('linear projections',nr,nc,step,flush=True)
    out=defaultdict(dict)
    for i in range(0,nr,step):
        h=min(i+step,nr)
        T=full(Slice(A,i,h),L,R,show)
        for g,Y in T.items():
            X=out[g]
            for k,t in Y.items():
                if k not in X:X[k]=Mat(nr,nc)
                v=X[k]
                for r,row in enumerate(t.tolist()):
                    for c,q in enumerate(row):
                        if q:v[i+r,c]=q
        del T
        if show:print('Taylor lanes',i,h,sum(map(len,out.values())),flush=True)
    return out
strong=private(original,packsplit=packs)
