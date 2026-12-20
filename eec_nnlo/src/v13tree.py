"""Four-dimensional independent tests using the unexpanded sums of tree traces."""
from v8trace import rrblocks,root,C,defaultdict,permutations,combinations
from v11col import read,operator,pairs
from math import prod
from functools import lru_cache
from scipy.sparse import coo_matrix
import numpy as np
R=np.longdouble
cols=('FFF','FFA','FAA','FFf','FAf')
class Eval:
    def __init__(self,n,rows):
        perms=list(permutations(range(n)))
        self.perm=perms
        edges=list(combinations(range(n),2))
        self.idx=tuple(np.array([[(p[i],p[j]) for i,j in edges] for p in perms]).transpose(2,0,1))
        self.den=np.array([list(E)+[0]*(6-len(E)) for c,E,p in rows])
        self.proj=np.array([[float(k==c)for c,E,p in rows] for k in (cols if n==5 else tuple('FAMNDE'))],R)
        self.sums=np.array([[m==0]+[int((m>>i)&(m>>j)&1) for i,j in edges] for m in range(2**n)],R)
        basis={};row=[];col=[];val=[]
        for i,(_,_,p) in enumerate(rows):
            for exp,w in p.terms():
                col.append(basis.setdefault(exp,len(basis)))
                row.append(i);val.append(float(w))
        self.p=coo_matrix((np.array(val,R),(row,col)),shape=(len(rows),len(basis))).tocsr()
        self.mon=np.array(list(basis),dtype=int).T
    def __call__(self,M):
        u=M[self.idx]
        d=self.sums@np.vstack([np.ones(len(u)),u.T])
        den=np.prod(d[self.den],axis=1)
        w=1
        for m,v in zip(self.mon,u.T):
            w=w*np.array([v**j for j in range(1+max(m))])[m]
        return self.proj@((self.p@w)/den)
@lru_cache(None)
def five():
    a=defaultdict(lambda:C.constant(0))
    for src in ('RRg','RRq','RRi'):
        for c,u,ext,p in rrblocks(src):
            if u(0):a[c,tuple(sorted(ext))]+=p*u(0)/12
    rows=[(c,E,p)for (c,E),p in a.items()if p]
    tree=Eval(5,rows)
    tree.double=[(c,E,p) for c,E,p in rows if any(k.bit_count()==2 and E.count(k)==2 for k in E)]
    return tree
@lru_cache(None)
def four():
    t=Eval(4,[(c,E,p.subs({6:0}))for c,r in read().items() if c!='S' for E,p in r.items()])
    # mapped ordering P k l m; distinguish quark (incl. antiquark) from gluon parent
    a=np.zeros((2,5,6,24),R)
    for j,p in enumerate(t.perm):
        edge=pairs.index(tuple(sorted((p.index(0),p.index(1)))))
        for tag in ('RRg','RRi','RRq'):
            g=int(tag=='RRg' and p.index(0)>=2)
            for c,r in operator(tag,edge).items():
                for k,v in r.items():a[g,cols.index(c),'FAMNDE'.index(k),j]+=float(v)/24
    return t,a
if __name__=='__main__':
    import time
    f=five();g,a=four()
    print(f.p.shape,g.p.shape)
    t=time.time()
    for j in range(3):print(f((np.ones((5,5),R)-np.eye(5))/10).sum(axis=1),time.time()-t)
