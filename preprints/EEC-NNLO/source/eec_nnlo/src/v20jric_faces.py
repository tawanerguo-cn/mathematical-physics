"""Candidate zero slopes from positive-polynomial faces of the stereo axes."""
from v20jric_d import X,Y,a,d,h,c,A,B,C,S,H,D,L,U,rows
from itertools import product
from math import gcd
import numpy as np

def faces(j,lim=2):
    forms=(X,Y,S,a,U,D,L,B,d,1+a+d,d*S+a,h,c,1+c)
    # c in [0,1], examine the c=0 side. The corrected factor (1-c)^(sigma*b-1)
    # has zero scaling weight there. At c=1, C and D remain positive with
    # unchanged support in the other variables, and sigma is nonzero.
    perms=(1 if j==0 else 4,4,-8,0,0 if j==0 else -3,2,-3 if j==0 else 0,0,1,-2,0,0,0,0)
    mats=[np.array([tuple(map(int,u[:6]))for u,t in q.terms()])for q in forms]
    data=np.array([v for v in product(*([range(-lim,lim+1)]*5+[range(-lim,1)]))if gcd(*v)==1])
    V=np.stack([np.max(data@M.T,axis=1)for M in mats],axis=1)
    out=[]
    for z in np.nonzero(V@perms==0)[0]:
        v=data[z]
        zz=[]
        for q,M in enumerate(mats):
            if not perms[q] and q not in (7,10,13):continue
            L0=M[M@v==V[z,q]]
            for m in L0[1:]:zz.append(m-L0[0])
        if len(zz)<5 or np.linalg.matrix_rank(zz)<5:continue
        w=V[z]
        out.append((tuple(map(int,v)),w))
    return out

def audit(j):
    T=rows(j)
    for v,w in faces(j,3):
        # dx dy da dd dh dc
        w=np.array(w,dtype=int)
        base=sum(v)-v[3]-w[7]+w[9]-w[10]
        x=np.array(list(T))@w[:7]+base
        print(j,v,'max',max(x),'rows',sum(x>=0),'lead',sum(x==max(x)),flush=True)
if __name__=='__main__':
    for j in (0,2):audit(j)
