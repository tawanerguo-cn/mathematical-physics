"""Exact t-axis moments for the (13,14) projection, before folding.

All integer arrays which carry periods use Python ints.  The sparse 882 by
882 connection matrices have small integer entries.  No PSLQ is used.
"""
from functools import lru_cache
import itertools
import math
import json
from pathlib import Path
from collections import defaultdict
import sympy as s
import numpy as np
from scipy.sparse import csr_matrix,eye
from v20jettwin_107project import csr,connection,boundary_vectors,decomp
from v20jettwin_107exact import periods,top

loc=Path(__file__).resolve().parents[1]
M=[csr(A)for A in connection()[2]]
EV=tuple(decomp(connection()[2][0]))
V=boundary_vectors()
def swp():
    idx=[]
    for i,j,k in itertools.product(range(6),range(7),range(21)):
        ii=7-i if i in (3,4)else i
        jj=7-j if j in (3,4)else j
        idx.append((147*ii+21*jj+k,1 if k<18 else -1))
    j,v=zip(*idx)
    P=csr_matrix((v,(range(882),j)),shape=(882,882))
    assert (P@P-eye(882,dtype=np.int64)).nnz==0
    assert all((A@P-P@A).nnz==0 for A in M[1:])
    assert ((P@M[0])+(M[0]+M[1]+M[2]+2*M[3]+2*M[4])@P).nnz==0
    return P
P=swp()

def mv(A,X):
    """Sparse times arbitrary-precision dense, one or many columns."""
    y=np.zeros((A.shape[0],X.shape[1]),dtype=object)
    i=np.flatnonzero(np.diff(A.indptr))
    if i.size:
        z=A.data.astype(object)[:,None]*X[A.indices]
        y[i]=np.add.reduceat(z,A.indptr[i],axis=0)
    return y
def expand(v):
    for a in s.Add.make_args(s.expand(v)):
        if not a:continue
        q,r=a.as_coeff_Mul()
        assert q.is_Rational and not r.free_symbols
        yield r,q

def columns(n=5):
    G=periods(n)
    C=top(G,n)
    topterms=defaultdict(list)
    topcharge=defaultdict(list)
    for key,base in V.items():
        a=key[0]+(5 if key[1]==2 else -2)
        assert np.all(M[1]@base==2*a*base) and np.all(P@base==-base)
        for j,c in enumerate(C.get(key,[])):
            for h,q in expand(c):
                topterms[j,h].append((q,base))
                topcharge[j,h].append((-q/(2*a),base))
    # The three columns are tangent t=0 moment, full t=1 moment
    # including the upper endpoint primitive, and the moment at -1.
    data=defaultdict(list)
    def put(k,h,i,w,q):
        if h.has(s.log(2),s.polylog) and q:
            data[k,h].append((i,w,int(q.p),int(q.q)))
    for (j,h),Q in topcharge.items():
        for q,base in Q:put(j,h,1,base,q)
    for (j,h),Q in topterms.items():
        if j>=n:continue
        D=math.lcm(*(int(q.q)for q,a in Q))
        base=sum((int(q*D)*a.astype(object)for q,a in Q),np.zeros(882,dtype=object))
        def visit(w,row):
            for i in range(3):
                a=G(tuple((0,1,-1)[u] for u in w+(i,)))
                if a:
                    for e,r in expand(a*h):put(j+len(w)+1,e,i,row,(-1)**len(w)*r/D)
            if j+len(w)+1<n:
                for i in range(3):visit(w+(i,),mv(M[i],row[:,None])[:,0])
        visit((),base)
    labels=sorted(data,key=lambda q:(q[0],str(q[1])))
    out=np.zeros((3,882,len(labels)),dtype=object)
    den=[]
    for col,key in enumerate(labels):
        d=math.lcm(*(t for _,_,_,t in data[key]))
        den.append(d)
        for i,a,u,v in data[key]:
            out[i,:,col]+=a.astype(object)*(u*(d//v))
    assert all(type(q)==int for q in out.flat)
    return labels,den,out

