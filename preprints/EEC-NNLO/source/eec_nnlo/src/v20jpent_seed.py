"""Tangential constants of real-axis Euler pushforwards with separated pole scales."""
from collections import defaultdict
from functools import lru_cache
import time
import sympy as s
from flint import fmpq as Q, fmpq_mat as Mat
from v20jric_rend import split,column,vecaddsym,dpseudo,solve,recombine
from v20rvjet_rat import reg,gamma
from v20jric_seven import word as alternate
from v20rvjet_period import word as regular
def plus(d,x,k=1):
    for c,g in x.items():
        if g:d[c]+=g*k
def clean(d):return {c:x for c,x in d.items()if x}
@lru_cache(None)
def letter(w):
    if -1 in w or len(w)>6:return alternate(w)
    return regular(w)
def passage(M,Y,inverse=False):
    n=M[0].nrows();cap=len(Y)-1
    poles=sorted(k for k in M if M[k])
    acc=[column(n) for i in Y]
    I={j:[column(n)for i in Y]for j in M}
    for k,start in enumerate(Y):
        for c,v in start.items():
            if not v:continue
            def step(w,t):
                l=k+len(w)
                if inverse:
                    p=letter(w[::-1])*(-1)**len(w)
                    if p:vecaddsym(acc[l],c*p,t)
                elif l<cap:
                    for i in M:
                        q=letter((i,)+w)
                        if q:vecaddsym(I[i][l+1],c*q,t)
                if l<cap:
                    for i in poles:
                        z=M[i]*t
                        if z:step((i,)+w,z)
            step((),v)
    if not inverse:
        for l,v in enumerate(Y):
            plus(acc[l],v)
            for i,R in M.items():
                for c,x in I[i][l].items():
                    if x:acc[l][c]+=R*x
    return [clean(q)for q in acc],I
def local(A,D,Y):
    # dlog(x), dlog(x+1) and/or dlog(x-1) on the whole positive line.
    n=A.nrows();L0=Mat(n,n)
    B=D.get(-1,L0);C=D.get(1,L0)
    if 1 not in D:
        Z,V=passage({0:A,1:-A-B},Y)
        out={0:V[0],-1:[column(n)for _ in Y]}
        for i,w in enumerate(V[1]):
            plus(out[0][i],w,-1);plus(out[-1][i],w,-1)
        return Z,out
    m={0:A,**D};r={0:-A-B-C,**D}
    mid,I=passage(m,Y)
    for k,v in enumerate(mid):
        for c,x in v.items():
            assert not C*x,('nonapparent',k,c)
    Z,_=passage(r,mid,True)
    back,R=passage(r,Z)
    assert back==mid
    for j in I:
        for i,w in enumerate(I[j]):
            plus(w,R[0][i])
            if j:plus(w,R[j][i],-1)
    return Z,I
def normalize(expr,axis,small):
    names=tuple(expr.context().names())
    idx=names.index(axis)
    ix=[names.index(i) for i in small if i in names]
    h=defaultdict(list)
    for m,c in expr.terms():
        assert m[idx]in (0,1)
        h[m[idx]].append((tuple(int(m[i])for i in ix),Q(c)))
    assert h[1]
    if not h[0]:return None
    a,x=min(h[0]);b,y=min(h[1])
    assert x==y or x==-y,(axis,expr,x,y)
    return tuple(i-j for i,j in zip(a,b)),int(-x/y)
def axes(xp,order):
    seq=order[:order.index(xp.name)]
    return [normalize(P,xp.name,seq)for P in xp.poles]
def initial(n=6):
    g=[s.S.One]
    for j in range(1,n+1):
        g.append(s.expand(sum((g[j-k]*(-1)**k*s.zeta(k)*(2**k+(-1)**k-1)for k in range(2,j+1)),s.S.Zero)/j))
    return [s.Matrix([int(i==0),0,g[i]/2,0])for i in range(n+1)]
def start0(xp,Y,order='ahXY'):
    zero=Mat(xp.n,xp.n)
    ids=axes(xp,order)
    assert ids[0]is None and all(v for v in ids[1:])
    groups=sorted({v[0]for v in ids[1:]},reverse=True)
    if not isinstance(Y[0],dict):Y=[split(g)for g in Y]
    n=xp.n;A=xp.M[0]
    W=[[column(n)for _ in Y]for p in ids]
    start=Y
    for v in groups:
        idx=[i for i,w in enumerate(ids)if i and w[0]==v]
        D=defaultdict(lambda:Mat(n,n))
        for i in idx:D[ids[i][1]]+=xp.M[i]
        print('local',xp.name,v,idx,list(D),flush=True)
        Y,T=local(A,dict(D),Y)
        for i,w in enumerate(ids):
            if not i or w[0]>v:z=0
            elif w[0]==v:z=w[1]
            else:continue
            for cur,t in zip(W[i],T[z]):plus(cur,t)
        A+=sum(D.values(),zero)
    return W,start,Y,A
def ends(xp,packet):
    W,start,Y,A=packet
    L=xp.M[0]
    pl=dpseudo(L);pr=dpseudo(A)
    for k in range(len(start)):
        for c,x in start[k].items():
            if getattr(xp,'endpoint',None)==0:
                assert not L*x
            else:W[0][k][c]+=solve(L,pl,x)
        for c,x in Y[k].items():
            g=solve(A,pr,x)
            for D in W:D[k][c]-=g
    return W
def project(xp,W,left=None):
    out=[]
    for k in range(len(W[0])):
        d=column(xp.n);tot=[]
        for M,B,D in zip(xp.M,xp.B,W):
            Y=column(B.nrows()if B is not None else 0)
            for c,x in D[k].items():
                d[c]+=M*x
                if B is not None:Y[c]+=B*x
            if B is not None:tot+=recombine(Y,B.nrows())
        if left is not None:plus(d,left[k])
        assert not clean(d),(xp.name,k,list(clean(d))[:2])
        assert len(tot)==xp.d
        out.append(s.Matrix(tot))
    return out
def axis(xp,Y,order='ahXY'):
    packet=start0(xp,Y,order)
    left=packet[1]if getattr(xp,'endpoint',None)==0 else None
    return project(xp,ends(xp,packet),left)
def boundary(stage,xp_list,n=6):
    Y=initial(n)
    for xp in xp_list[:stage]:
        Y=axis(xp,Y)
    return Y
if __name__=='__main__':
    from v20rvjet_push import chain,det2
    g=chain(det2(),'YX')
    T=boundary(2,g)
    print(T[0],T[2])

def endpoint(M,D):
    from v20rvjet_afinal import inv
    pseudo,P=inv(M)
    aa=[];zz=[]
    for d in D:
        a=column(M.nrows());z=column(M.nrows())
        for c,x in d.items():
            v=P*x
            assert not M*v,('log endpoint',c)
            a[c]+=pseudo*x;z[c]+=v
        aa.append(clean(a));zz.append(clean(z))
    return aa,zz
def terminal(G,Y=None):
    """SymPy columns in increasing weights.
    Returns poles, W[axis index][weight], finiteLeft[weight], finiteRight[weight].
    """
    from v20rvjet_push import P
    if Y is None:Y=boundary(len(G),G)
    class End:pass
    z=End()
    z.name='a';z.n=G[-1].d
    order={'a':0,'a + 1':1,'a - 1':2}
    supp=G[-1].next
    extra=[M for k,M in supp.items()if str(P[k])not in order]
    if extra:
        V=[x for v in Y for c,x in split(v).items()]
        n0=-1
        while True:
            W,n=Mat([x.transpose().tolist()[0]for x in V]).rref()
            if n==n0:break
            n0=n
            V=[Mat([w]).transpose()for w in W.tolist()[:n]]
            assert not any(M*x for x in V for M in extra)
            V=V+[M*x for x in V for M in supp.values()]
    ii=sorted([k for k in supp if str(P[k])in order],key=lambda k:order[str(P[k])])
    z.poles=[P[k]for k in ii]
    z.M=[G[-1].next[k]for k in ii]
    W,L,R0,S=start0(z,Y)
    a,left=endpoint(z.M[0],L)
    b,right=endpoint(S,R0)
    for i in range(len(Y)):
        plus(W[0][i],a[i])
        check=column(z.n)
        for w,M in zip(W,z.M):
            plus(w[i],b[i],-1)
            for c,x in w[i].items():check[c]+=M*x
        plus(check,right[i],-1);plus(check,left[i])
        assert not clean(check)
    def syms(D):
        return [s.Matrix(recombine(d,z.n))for d in D]
    return z.poles,list(map(syms,W)),syms(left),syms(right)

