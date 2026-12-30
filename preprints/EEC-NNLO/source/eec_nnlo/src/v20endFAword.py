"""Exact endpoint projection and two-sided word contractions in the last ray."""
from v20endFAhor import *
from v20mzv import MZV
from v20stage import projector,join
from flint import fmpq_poly as Poly,fmpz_mat
from scipy.sparse import csr_matrix
import sympy as sy
import numpy as np
from math import lcm
from itertools import product

def integers(M):
    # Return a common denominator and an object array of exact integers.
    R=M.tolist()
    d=lcm(*(int(x.q)for row in R for x in row))
    return d,np.array([[int(x.p)*(d//int(x.q))for x in row]for row in R],dtype=object)
def applyint(A,X):
    # An int64 dot product is safe on each limb by the absolute row-sum bound.
    if not hasattr(A,'limbs'):
        n=int(abs(A).sum(axis=1).max())
        A.limbs=max(1,61-n.bit_length())
    k=A.limbs
    V=np.asarray(X,dtype=object)
    if not V.size:return V
    top=max(abs(int(V.min())),abs(int(V.max())))
    if not top:return V*0
    if top.bit_length()<=k:return (A@V.astype(np.int64)).astype(object)
    W=np.zeros((A.shape[0],V.shape[1]),dtype=object)
    Y=V
    for i in range((top.bit_length()+k-1)//k):
        if i+1==(top.bit_length()+k-1)//k:
            z=Y.astype(np.int64)
        else:
            z=(Y&((1<<k)-1)).astype(np.int64)
            Y=Y>>k
        W+=((A@z).astype(object)<<(i*k))
    return W
def scaled(D,dim):
    den=lcm(*(int(z.q)for M in D for row in M for j,z in row))
    def one(M):
        T=[(i,j,int(z*den)) for i,row in enumerate(M)for j,z in row]
        if not T:return csr_matrix((dim,dim),dtype=np.int64)
        i,j,v=zip(*T)
        return csr_matrix((v,(i,j)),shape=(dim,dim),dtype=np.int64)
    return den,[one(M)for M in D]
def annihilator(A):
    n=A.shape[0]
    rng=np.random.default_rng(897425)
    v=rng.integers(1,1001,(n,1)).astype(object)
    w=rng.integers(1,1001,(1,n)).astype(object)
    vals=[]
    for bound in (26,46,72,110):
        while len(vals)<2*bound:
            vals.append(int((w@v)[0,0]))
            v=applyint(A,v)
        H=Mat([vals[i:i+bound]for i in range(bound)])
        R,r=H.rref()
        if r<bound:
            assert all(R[i,i]==1 for i in range(r))
            return Poly([-R[i,r]for i in range(r)]+[1])
    raise ArithmeticError('degree exceeds projection bound')
def drazin(A,X,T,verbose=False):
    # A is an integer multiple of the operator. D and P are checked
    # exactly on every input vector, independent of the guessed polynomial.
    f=annihilator(A)
    r=next(i for i,c in enumerate(f.coeffs())if c)
    h=Poly(f.coeffs()[r:])
    z=Poly([0,1])
    if h.degree()<=0:
        D=Poly([0])
    else:
        unit,g,_=(z**(r+1)).xgcd(h)
        assert unit==Poly([1])
        D=(g%h)*z**r
    if verbose:print('Drazin',A.shape[0],f.degree(),r,flush=True)
    C=D.coeffs()
    n=lcm(*(int(v.q)for v in C))
    def act(V):
        U=V*0
        for c in C[::-1]:U=applyint(A,U)+V*int(c*n)
        return U
    U=act(X)
    P=n*X-applyint(A,U)
    test=P
    for _ in range(r):test=applyint(A,test)
    assert not np.any(test),'annihilator missed a generalized eigenspace'
    return n,U*T,P

def mzv_product(A,B,Z):
    X=Z.expressions(A)
    Y=Z.expressions(B)
    T=Mat(len(X)*len(Y),Z.r)
    for i,v in enumerate(X):
        for j,w in enumerate(Y):
            for e in sy.Add.make_args(sy.expand(v*w)):
                if not e:continue
                c,t=e.as_coeff_Mul()
                if t in Z.basis:T[i*len(Y)+j,Z.basis.index(t)]+=Q(str(c))
    return T

def asmatrix(M):return Mat([[Q(int(t))for t in row]for row in M.tolist()])
def boundary(L,N=6):
    Z=MZV(N)
    left,right=L.S
    # Inputs stored in the weight-eight basis.
    A=Mat([r[:Z.r]for r in left[2].tolist()])
    B=Mat([r[:Z.r]for r in right[2].tolist()])
    C=mzv_product(A,B,Z)
    T,(M,R)=scaled([L.M[0],L.right],L.n)
    Cden,X=integers(C)
    V=[Mat(C.nrows(),C.ncols())for i in range(2)]
    mats=(M,-R)
    def step(Y,w):
        if len(w)==N:return
        Q0=asmatrix(Y)/Q(Cden*T**len(w))
        for i,m in enumerate(mats):
            v=(i,)+w
            if v in Z.actions:V[i]+=Q0*Z.actions[v]
            if len(v)<N:step(applyint(m,Y),v)
    step(X,())
    F=C+Mat(M.toarray().tolist())*V[0]/T-Mat(R.toarray().tolist())*V[1]/T
    n,D,P=drazin(M,X,T)
    A0=asmatrix(D)/(Cden*n)
    H0=asmatrix(P)/(Cden*n)
    den,Y=integers(F)
    n,D,P=drazin(R,Y,T)
    A1=asmatrix(D)/(den*n)
    H1=asmatrix(P)/(den*n)
    out=[V[0]-V[1]+A0-A1]+[-V[1]-A1 for _ in range(L.s-1)]
    return Z,join(*out,H0,H1)

def weights(X,idx,color):
    D=json.loads((results/f'v20endFAhor_{idx}_{X.case}_{color}.json').read_text(encoding='utf8'))
    low=min(t[2]for t in D)
    M=[Mat(X.n,cap-low)for j in range(X.s+2)]
    for i,j,k,v in D:M[i][j,k-low]=Q(v)
    return low,M

def covectors(X,V,den,M):
    # y=z/(1-z), so the finite letters are 0,1/2 and 2, plus endpoint 1.
    S=sum(V[:X.s],Mat(X.n,V[0].ncols()))
    assert 1 not in X.ids or 4 not in X.ids
    extra=(4 if 4 in X.ids else 1,3)
    W=[V[0],-S]+[V[X.ids.index(i)]if i in X.ids else Mat(X.n,S.ncols())for i in extra]
    Z=csr_matrix(M[0].shape,dtype=np.int64)
    mats=[M[0],-sum(M,Z)]+[M[X.ids.index(i)]if i in X.ids else Z for i in extra]
    w=S.ncols()
    c,T=integers(join(*[A.transpose() for A in [*W,*V[-2:]]]).transpose())
    p,D,P=drazin(mats[0].transpose().tocsr(),np.hstack((T[:,:w],T[:,4*w:5*w])),den,True)
    U0=D[:,:w]+P[:,w:]
    q,D,P=drazin((-mats[1]).transpose().tocsr(),np.hstack((T[:,w:2*w],T[:,5*w:])),den,True)
    U1=D[:,:w]+P[:,w:]
    base=q*U0+p*U1
    modified=[q*den*T[:,i*w:i*w+w]+applyint(A.transpose().tocsr(),U1)for i,A in enumerate(mats)]
    return mats,(c*p*q,base),(c*q*den,modified)

def formwords(idx,case,color=4,verbose=True,chart=None):
    tic=perf_counter()
    X=Horizontal(Vertical(case,idx in (62,763)))if chart is None else chart
    low,V=weights(X,idx,color)
    N=cap-1-low
    Z,C=boundary(X.L,N)
    if verbose:print('boundary',idx,case,X.n,N,round(perf_counter()-tic,2),flush=True)
    T,M=scaled(X.M,X.n)
    mats,(d,U),(r,W)=covectors(X,V,T,M)
    c,B=integers(C)
    out=defaultdict(Q)
    def emit(i,h,word,q):
        n=i+Z.w[h]+len(word)
        if n<=N:out[n+low,h,word]+=q
    v=asmatrix(U.T)*C/d
    for i,row in enumerate(v.tolist()):
        for h,t in enumerate(row):
            if t:emit(i,h,(),t)
    if verbose:print('projected',round(perf_counter()-tic,2),flush=True)
    # Split every word in the middle and contract in exact integer arithmetic.
    L,R={},{}
    for n in range(1,N+1):
        p=(n+1)//2
        q=n-p
        if p not in L:
            data=[]
            for w in product(range(4),repeat=p):
                a=W[w[0]][:,:N-n+1]
                for j in w[1:]:a=applyint(mats[j].transpose().tocsr(),a)
                for i,u in enumerate(a.T):
                    if np.any(u):data.append((w,i,u.tolist()))
            L[p]=data
        if q not in R:
            data=[]
            for w in product(range(4),repeat=q):
                a=B[:,[i for i,t in enumerate(Z.w)if t+n<=N]]
                for j in reversed(w):a=applyint(mats[j],a)
                for i,u in enumerate(a.T):
                    if np.any(u):data.append((w,i,u.tolist()))
            R[q]=data
        a=[t for t in L[p]if t[1]+n<=N]
        f=[t for t in R[q]if Z.w[t[1]]+n<=N]
        if not a or not f:continue
        A=fmpz_mat([u for _,_,u in a])
        H=fmpz_mat([u for _,_,u in f])
        Y=A*H.transpose()
        denom=r*c*T**(n-1)
        for i,(l,k,_)in enumerate(a):
            for j,(s,h,_)in enumerate(f):
                if Y[i,j]:emit(k,h,l+s,Q(Y[i,j],denom))
        if verbose:
            print('words',n,Counter(tuple(sorted(set(w)&{2,3}))for i,h,w in out if len(w)==n and out[i,h,w]),round(perf_counter()-tic,2),flush=True)
        if n%2==0:L.pop(p,None)
        else:R.pop(q,None)
    data=[[i,h,tuple(4 if k==2 and 4 in X.ids else k for k in w),str(c)]
          for (i,h,w),c in sorted(out.items())if c]
    (results/f'v20endFAword_{idx}_{case}_{color}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    return data
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):
        for c in (0,1):formwords(idx,c)
