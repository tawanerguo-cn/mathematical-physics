"""Positive-ray integration of a regular-singular logarithmic system in b.
The primitive in a moving root is b times the finite-part ray integral.
"""
from v20connection import *
from flint import fmpq_mat as Mat, fmpq as Q
from math import factorial

def eye(n):return Mat([[int(i==j)for j in range(n)]for i in range(n)])
def join(*rows):
    return Mat([v for m in rows for v in m.tolist()])
def exact(M):return Mat(M.toarray().tolist())
def projector(A):
    """Spectral projection at 0 and the Drazin inverse, over Q."""
    n=A.nrows();I=eye(n);O=Mat(n,n)
    if A==O:return I,O,1
    try:return O,A.inv(),0
    except (ValueError,ZeroDivisionError):pass
    power=A;rank=A.rank();k=1
    while True:
        T=A*power
        if T.rank()==rank:break
        power=T;rank=T.rank();k+=1
    if rank==0:return I,O,k
    R,_=power.rref()
    ids=[];m=0
    for i in range(rank):
        while not R[i,m]:m+=1
        ids.append(m);m+=1
    U=Mat([[row[i]for i in ids]for row in power.tolist()])
    V=Mat(R.tolist()[:rank]);assert U*V==power
    P=I-U*(V*U).inv()*V
    D=(A+P).inv()*(I-P)
    assert P*A==A*P and P*P==P and D*A==I-P and A*D==I-P
    return P,D,k

def pivot(R,rank):
    ids=[];k=0
    for i in range(rank):
        while not R[i,k]:k+=1
        ids.append(k);k+=1
    return ids
def columns(Q,ids):return Mat([[r[i]for i in ids] for r in Q.tolist()])
def rows(Q,ids):
    v=Q.tolist()
    return Mat([v[i]for i in ids])
def subspace(W,V):
    """Smallest subspace containing the boundary and closed under the residues."""
    n=V.nrows();nextV=V
    R=Mat(0,n);rk=0
    prev=None
    while True:
        C=join(R,nextV.transpose())
        r,m=C.rref()
        if m==rk:break
        R=Mat(r.tolist()[:m]);k=pivot(R,m)
        fresh=set(k) if prev is None else set(k)-prev
        new=rows(R,[j for j,l in enumerate(k)if l in fresh])
        prev=set(k);rk=m
        if m==n or not W:break
        nextV=join(*[new*M.transpose()for M in W.values()]).transpose()
    if not rk:raise ArithmeticError('empty period span')
    E=R.transpose()
    assert E*rows(V,k)==V
    D={}
    for f,M in W.items():
        T=M*E
        A=rows(T,k)
        assert T==E*A
        D[f]=A
    return D,rows(V,k),E
