"""Contract the new parallel weight with the unchanged signed-ray periods."""
from collections import Counter,defaultdict
from math import lcm,comb
import json,gzip
import sympy as sy
import numpy as np
from scipy.sparse import csr_matrix
from v20rfdbl import filename,save
from v20rfdbl_parallel import K,load,Q
from v20jetdbl_contract import read,alphabet,act,matrix
import v20jetdbl_terminal as term
from v20jetdbl_terminal import Ring,O,apart,integ,jet,periods,expr
from v20jetdbl_stage import gamma_ratio
from v20jetdbl_run import multiply

def source(label):
    original='endpoint'if label=='endpoint'else 'mats'
    try:return read(original)
    except FileNotFoundError:
        from v20rfdbl_parallel import ready,Stage
        from v20jetdbl_sboundary import signed_boundary,mat,pp
        X,C,_=ready(False)
        L=Stage(X.outconn,(1,2))
        if label=='endpoint':
            V=signed_boundary(L,C,K)
            return [[[(list(map(int,m)),int(c.p),int(c.q))for m,c in z.terms()]for z in v]for v in V]
        D=L.connection()
        return [(str(pp(k)),[[(j,int(c.p),int(c.q))for j,c in row]for row in mat(D[k])])for k in sorted(D)]

def build():
    L=source('mats')
    assert [k for k,d in L]==alphabet()
    mats=[]
    for k,S in L:
        W=np.zeros((720,720),dtype=np.int64)
        for i,row in enumerate(S):
            for j,n,d in row:
                assert 18%d==0
                W[i,j]=n*(18//d)
        mats.append(csr_matrix(W))
    H,V=load(1)
    a=max(int(g.degrees()[1])for g in V.values())+1
    A={}
    for i in sorted({k for k,j in V}):
        W=np.zeros((a,720),dtype=np.int64)
        D=lcm(*(int(c.q)for (k,j),P in V.items()if i==k for m,c in P.terms()))
        for (k,j),P in V.items():
            if i!=k:continue
            for (yp,t),v in P.terms():
                assert not yp and t<a
                W[int(t),j]=int(v*D)
        A[i]=W,D
    S=source('endpoint')
    B={}
    for k,V in enumerate(S[:K+1]):
        D=lcm(*(d for row in V for m,n,d in row))
        W=sorted({tuple(m)for row in V for m,n,d in row})
        if not W:continue
        G=np.zeros((720,len(W)),dtype=np.int64)
        for j,row in enumerate(V):
            for m,n,d in row:G[j,W.index(tuple(m))]=n*(D//d)
        B[k]=G,D,W
    return mats,A,B,H,a

def letters(a,k):
    for _ in range(k):
        a,x=divmod(a,7)
        yield x

def contract():
    mats,A,B,powers,width=build()
    out=defaultdict(lambda:defaultdict(Q))
    for i,(U,d)in A.items():
        H=U
        for l in range((K-i)//2+1):
            if l:H=np.vstack([act(H.T,M.T).T for M in mats])
            for j,(V,f,keys)in B.items():
                if i+j+l*2>K:continue
                G=V
                for m in range(l+2):
                    if m:G=np.hstack([act(G,M)for M in mats])
                    if m<l or i+j+l+m>K:continue
                    W=matrix(H,G)
                    for r,row in enumerate(W):
                        for c,v in enumerate(row):
                            if not v:continue
                            word=tuple(letters(r//width,l))+tuple(letters(c//len(keys),m))[::-1]
                            k=i+j+l+m
                            out[k,word,keys[c%len(keys)]][r%width]+=Q(int(v),d*f*(18**(l+m)))
        print('completed',i,len(out),flush=True)
    packed=[]
    for (k,w,p),row in out.items():
        q=[(j,int(c.p),int(c.q))for j,c in row.items()if c]
        if q:packed.append((k,w,p,q))
    print('distribution',Counter((k,len(w))for k,w,p,q in packed))
    print('letters',Counter(t for k,w,p,q in packed for t in w))
    with gzip.open(filename(1,'parallel_words','json.gz'),'wt',encoding='utf8')as f:
        json.dump([powers,packed],f)

def finish():
    term.periods6=periods(6)
    V=defaultdict(lambda:O)
    with gzip.open(filename(1,'parallel_words','json.gz'),'rt',encoding='utf8')as f:
        powers,words=json.load(f)
    assert not any(powers[3:]),powers
    for k,w,mon,row in words:
        assert set(w)<={0,1,2}
        u0=Ring.from_dict({tuple(mon):1})
        for j,n,d in row:
            for (i,t),f in apart((j+powers[0],*powers[1:3])).items():
                V[k,tuple(w),i,t]+=u0*f*Q(n,d)
    print('building',len(V),flush=True)
    R=defaultdict(lambda:O);bounds=defaultdict(lambda:O)
    for (k,w,i,t),val in V.items():
        if not val:continue
        if t>=0:
            for r in range(t+1):
                for n in range(r+2):
                    for j,h in enumerate(jet(w,True,n)):
                        bounds[k,1,n-r-2,j]+=val*Q(comb(t,r)*(-term.letters[i])**(t-r))*h
        else:
            if not i:
                for n in range(-t):
                    for j,h in enumerate(jet(w,False,n)):bounds[k,0,n+t,j]+=val*h
            if t==-1:
                for j,h in enumerate(jet(w,True,0)):bounds[k,1,-1,j]+=val*h
        R[k]+=val*integ(i,t,w)
    bad={k:str(expr(v))for k,v in bounds.items()if v}
    assert not bad,bad
    b=sy.Symbol('b')
    w=sy.series(16*(2-2*b)*(1-2*b)/((1+b)*(4+8*b)),b,0,K+1).removeO().expand()
    pref=multiply(gamma_ratio((-2,),(1,),K),[w.coeff(b,j)for j in range(K+1)])
    raw=[sy.expand(sy.re(expr(R[k])))for k in range(K+1)]
    full=multiply(raw,pref)
    assert not any(x.free_symbols for x in full)
    assert not any(full[:3])
    print('parallel',full,flush=True)
    save(1,'parallel',dict(powers=list(range(-K,1)),b={str(i-K):str(v)for i,v in enumerate(full)if v},
          numeric=[str(v.evalf(42))for v in full],oriented_raw=[str(expr(R[k]))for k in range(K+1)],
          denominator=powers,words=len(words),failed_endpoint_checks=bad))

if __name__=='__main__':
    import sys
    if 'finish'not in sys.argv:contract()
    finish()

