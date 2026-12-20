"""Torus pushforward by successive two-level directions for RV backward residues."""
from v20backrv_jet import *
from v20backweight import projection,weight,partial,coeff
from flint import fmpz_mat, fmpq_mat
from math import gcd
from itertools import product, combinations
from operator import add,sub
from v20backjet import tokey
from v20sector import Pull

def records(a=0,b=1016,lo=7,hi=8):
    return json.loads(gzip.decompress(filename('jet_%s_%s_%s_%s.json.gz'%(a,b,lo,hi)).read_bytes()))['rows']
def parts(obj):
    return map(obj.get,('i','d','r','init','cols','rows'))
def p0(P):
    assert all(x==1 and y==1 for q,x,y in P)
    return tuple(tuple(q)for q,x,y in P)
def dot(x,v):
    return sum(a*b for a,b in zip(x,v))
def direct(obj,check=True):
    i,d,r,A,cols,R=parts(obj);n=len(cols)
    U=list(map(p0,A))
    j,=[j for j,u in enumerate(U) if len(u)>1]
    N=fmpq_mat([[1,*v]for v in U[j]])
    assert N.ncols()==N.nrows()==n+1
    J=abs(N.det())
    assert J
    inv=N.transpose().inv()
    answer=defaultdict(Q)
    for c,l,p,m in R:
        if l>0:continue
        v0=[sum(m[k]*u[0][i]for k,u in enumerate(U)if k!=j)for i in range(n)]
        for e,x,y in p:
            a=inv*fmpq_mat([[-m[j]]]+[[x+t]for x,t in zip(e,v0)])
            A=[int(a[k,0])for k in range(n+1)]
            assert all(t>0 and t==a[k,0] for k,t in enumerate(A)),(i,d,A,list(inv),e,m)
            answer[c]+=Q(x,y)*prod(factorial(t-1)for t in A)/(J*factorial(-m[j]-1))
    return {c:v for c,v in answer.items()if v}
def high():
    T=defaultdict(Q);S=degrees('RV')
    for obj in records():
        i,d,r,A,cols,R=parts(obj)
        q=direct(obj)
        if not q:continue
        f,V=mfamily('RV',i)
        W=weight(V,S[i][1],r,cols,Pull(V,f.P),1,d)
        print(i,r,q,set(partial(W)))
        for c,v in q.items():
            for (m,j),a in partial(W).items():T[c,m,j]+=a*v
    print('sum',[(k,v)for k,v in sorted(T.items())if v])
if __name__=='__main__':high()
