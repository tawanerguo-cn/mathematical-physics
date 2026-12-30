"""Independent generalized unitarity checks of the bare vector-current RV tables.

Use explicit, on-shell tree amplitudes and SU(N) matrices. Do not import the
loop generators. D-dimensional Clifford traces have tr(1)=4. See v4test.md.
"""
import gzip, json, argparse, hashlib
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,product,permutations
from pathlib import Path
import numpy as np
from singlet_born import matrices

ROOT=Path(__file__).resolve().parents[1]
LABELS=('FFF','FFA','FAA','FFf','FAf','Fff','S')
def dot(p,q):
    return p[0]*q[0]-p[1:]@q[1:]
def sq(p):
    return dot(p,p)
def eta(d):
    return np.array([1]+[-1]*(d-1))
def subsets(p):
    return np.array([[int(i>>j)&1 for j in range(4)] for i in range(16)])@p
def point(d,seed):
    rng=np.random.default_rng(seed)
    while True:
        x=rng.normal(size=(3,3))
        x=np.vstack([x,-x.sum(axis=0)])
        p=np.pad(np.column_stack([np.linalg.norm(x,axis=1),x]),((0,0),(0,d-4)))
        p/=p[:,0].sum()
        if min(2*dot(u,v) for u,v in combinations(p,2))>.048:
            return p
def sample(p,A,seed):
    Q=subsets(p)[A]
    m=np.sqrt(sq(Q))
    rng=np.random.default_rng(seed*37+A)
    while True:
        v=rng.normal(size=len(Q)-1)
        v/=np.linalg.norm(v)
        k=Q/2+np.r_[Q[1:]@v,m*v+Q[1:]*(Q[1:]@v)/(Q[0]+m)]/2
        h=Q-k
        if min(dot(k,u)/k[0] for u in p)>.01 and min(dot(h,u)/h[0] for u in p)>.01:break
    assert max(abs(sq(k)),abs(sq(h)))<1e-14
    return k,h
def table(ch,suffix="kernel"):
    path=ROOT/('results/v4%s_%s.json.gz'%(ch,suffix))
    with gzip.open(path,'rt') as src:
        obj=json.load(src)
    n,d=obj.get('multiplier',[1,1])
    rows=[]
    for col,ext,loop,t in obj['rows']:
        if len(t[0])==4:t=[a[:3]+a[3] for a in t]
        a=np.array(t,np.int32)
        assert a.shape[1]==14
        rows.append((LABELS.index(col),ext,loop,a[:,0]*(1.*n/d)/a[:,1],a[:,2:].astype(np.int8)))
    return rows
def cut_tab(rows,p,A,k,h):
    """Residue at the pair (R,R+A) after common routing. Average k↔h."""
    p,k,h=[x.astype(np.longdouble) for x in (p,k,h)]
    P=subsets(p)
    ext={i:sq(u) for i,u in enumerate(P)}
    ext.update({-(1<<j):2*u[0] for j,u in enumerate(p)})
    se=[2*dot(u,v) for u,v in combinations(p,2)]
    res=np.zeros(len(LABELS),np.longdouble)
    cache={}
    for col,ed,ld,c,e in rows:
        for R in ld:
            if R&A or R+A not in ld:continue
            for j,v in enumerate((k,h)):
                if (R,j) not in cache:
                    l=-P[R]-v
                    s=np.r_[len(v),se,sq(l),[2*dot(l,u) for u in p]]
                    t=s[None,:]**np.arange(12)[:,None]
                    loop=[sq(l+u) for u in P]
                    assert max(abs(loop[R]),abs(loop[R+A]))<1e-13
                    cache[R,j]=t,loop
                t,loop=cache[R,j]
                den=[ext[x] for x in ed]+[loop[x] for x in ld if x not in (R,R+A)]
                num=c@np.prod(t[e,np.arange(12)],axis=1)
                res[col]+=num/(2*np.prod(den))
    return res.astype(float)
def adj(G,x):
    return G[0]@x.conj().swapaxes(-2,-1)@G[0]
def tr(x):
    return np.trace(x,axis1=-2,axis2=-1)*(4/x.shape[-1])
def slash(G,p):
    return np.einsum('a,aij->ij',p*eta(len(p)),G)
def prop(G,p):
    return slash(G,p)/sq(p)
def H(G,p,r,K):
    """Current with photon mu, gluon b. The gluon denominator is external."""
    return (G[None,:]@prop(G,p+K)@G[:,None]+G[:,None]@prop(G,-r-K)@G[None,:])
@lru_cache(None)
def gen(n):
    T=[]
    for i,j in combinations(range(n),2):
        x=np.zeros((n,n),complex);x[i,j]=.5;x[j,i]=.5;T.append(x)
        x=np.zeros((n,n),complex);x[i,j]=-.5j;x[j,i]=.5j;T.append(x)
    for i in range(1,n):
        T.append(np.diag([1]*i+[-i]+[0]*(n-i-1))/np.sqrt(2*i*(i+1)))
    T=np.array(T)
    assert np.allclose(np.einsum('aij,bji->ab',T,T),.5*np.eye(n*n-1))
    return T
@lru_cache(None)
def colors(n):
    T=gen(n)
    W=T[:,None]@T[None,:]
    triple=W[:,:,None]@T
    D=np.sum(np.trace(triple,axis1=-2,axis2=-1)**2).real/n
    X=np.trace(triple@triple,axis1=-2,axis2=-1).real.sum()/n
    dsq=np.sum((2*np.trace(triple+triple.swapaxes(0,1),axis1=-2,axis2=-1))**2).real/n
    return D,X,dsq
def cut_qq(p,k,l,anti=False):
    """Cut q(k) Q(l) -> q(p1) Q(p3), direct, X1, X2, vector singlet."""
    d=p.shape[1]
    G=matrices(d)
    a,b,c,e,K,L=[slash(G,x) for x in [*p,k,l]]
    i,j,m,r=p
    pair=l+(m if anti else r)
    left=H(G,k,j,pair)/sq(pair)
    born=adj(G,H(G,i,j,m+r))/sq(m+r)
    x1=adj(G,H(G,i,r,m+j))/sq(m+j)
    x2=adj(G,H(G,m,j,i+r))/sq(i+r)
    sw=adj(G,H(G,m,r,i+j))/sq(i+j)
    # axes (mu, born boson, left boson)
    w=np.einsum('i,j,k->ijk',-eta(d),eta(d),eta(d))
    W=np.zeros(4)
    for g,sg in zip(G,eta(d)):
        A=(a@g@K@left@b)[:,None]
        B=(-c@G@L@g@e if anti else c@g@L@G@e)[None,None]
        T=G[None,:,None]
        U,V=A@T,B@T
        R=[tr(A@born[:,:,None])*tr(V),tr(U@B@x1[:,:,None]),
           tr(A@x2[:,:,None]@V),tr(U)*tr(B@sw[:,:,None])]
        W+=sg*np.einsum('ijk,lijk->l',w,np.array(R).real)
    return W/(16*sq(i-k))
def basis(n):
    f=(n*n-1)/(2*n)
    return np.array([f**3,f*f*n,f*n*n,f*f/2,f*n/2,f/4,colors(n)[2]])
def pol(p):
    return np.pad(np.linalg.svd(p[None,1:])[2][1:],((0,0),(1,0)))
def triple(a,e,b,f):
    # both e and f transverse, a,b arbitrary lightlike momenta.
    return dot(e,f)*(a-b)+2*dot(e,b)*f-2*dot(f,a)*e
def M(G,p,r,a,e,b,f,photon=True):
    def order(a,e,b,f):
        E,F=slash(G,e),slash(G,f)
        U=-slash(G,triple(a,e,b,f))/sq(a+b)
        A=E@prop(G,p+a)
        if not photon:
            return A@F+U
        B=prop(G,-r-b)@F
        return ((A@F+U)@prop(G,p+a+b)@G+A@G@B
                +G@prop(G,-r-a-b)@(E@B+U))
    return np.array([order(a,e,b,f),order(b,f,a,e)])
def ward(G,p,r,a,b,photon=True):
    def raw(e,f):
        return slash(G,p)@M(G,p,r,a,e,b,f,photon)@slash(G,r)
    e,f=pol(a)[0],pol(b)[0]
    m=raw(e,f)
    norm=np.linalg.norm
    bag=[norm(raw(a/a[0],f)),norm(raw(e,b/b[0]))]
    if photon:bag.append(norm(np.einsum('a,maij->mij',eta(len(p))*(p+r+a+b),m)))
    return max(bag)/norm(m)
def cut_qg(p,k,l):
    """q(k)g(l) -> q(p1)g(p3). Output indexed by Born, right and left words."""
    d=p.shape[1]
    G=matrices(d)
    i,j,a,b=p
    I,J,K=[slash(G,u) for u in (i,j,k)]
    E,F,C=map(pol,(a,b,l))
    B=np.array([[J@adj(G,M(G,i,j,a,e,b,f))@I for f in F] for e in E])
    L=np.array([[K@M(G,k,j,l,c,b,f) for f in F] for c in C])
    R=np.array([[M(G,i,-k,a,e,-l,c,False) for c in C] for e in E])
    out=np.einsum('efrmij,ecujk,cfvmki,m->ruv',B,R,L,-eta(d),optimize=True).real
    return -out*4/(len(G[0])*32)
def cut_ggq(p,k,l):
    """Q(k) Qbar(l) -> g(p3)g(p4) times the photon 4-quark tree."""
    d=p.shape[1]
    G=matrices(d)
    i,j,a,b=p
    I,J,K,L=[slash(G,u) for u in (i,j,k,l)]
    E,F=map(pol,(a,b))
    B=np.array([[J@adj(G,M(G,i,j,a,e,b,f))@I for f in F] for e in E])
    R=np.array([[L@M(G,-l,-k,a,e,b,f,False)@K for f in F] for e in E])
    D=H(G,i,j,k+l)/sq(k+l)
    X=H(G,i,l,k+j)/sq(k+j)
    Y=H(G,k,j,i+l)/sq(i+l)
    w=np.einsum('i,j->ij',-eta(d),eta(d))
    t=4/len(G[0])
    rhs=np.einsum('efrmij,mxji->efrmx',B,D,optimize=True)
    lhs=np.einsum('efukl,xlk->efux',R,G,optimize=True)
    direct=np.einsum('efrmx,efux,mx->ru',rhs,lhs,w)
    x1=np.einsum('efrmij,mxjk,efukl,xli,mx->ru',B,X,R,G,w,optimize=True)
    x2=np.einsum('efrmij,xjk,efukl,mxli,mx->ru',B,G,R,Y,w,optimize=True)
    return np.array([direct.real*t,-(x1+x2).real])*t/32
@lru_cache(None)
def gcol(n):
    T=gen(n)
    w=T[:,None]@T[None,:]
    W=np.array([w,w.swapaxes(0,1)])
    QG=np.einsum('rabij,uacik,vcbkj->ruv',W.conj(),W,W,optimize=True)
    D=np.einsum('rabij,cij,ckl,uablk->ru',W.conj(),T,T,W,optimize=True)
    X=np.einsum('rabij,cik,uabkl,clj->ru',W.conj(),T,W,T,optimize=True)
    return QG.real/n,np.array([D,X]).real/n
def M4(p,w):
    """4-gluon tree coefficients multiplying f(ABX)f(CDX), f(ACX)f(DBX), f(ADX)f(BCX)."""
    a,b,c,d=p
    e,f,g,h=w
    def pairing(b,f,c,g,d,h):
        return -(dot(triple(a,e,b,f),triple(c,g,d,h))/sq(a+b)
                 +dot(e,g)*dot(f,h)-dot(e,h)*dot(f,g))
    return np.array([pairing(b,f,c,g,d,h),pairing(c,g,d,h,b,f),pairing(d,h,b,f,c,g)])
@lru_cache(None)
def fourcol(n):
    T=gen(n)
    w=T[:,None]@T[None,:]
    W=np.array([w,w.swapaxes(0,1)])
    f=(np.einsum('abij,cji->abc',W[0]-W[1],T)*(-2j)).real
    ff=np.einsum('abx,cdx->abcd',f,f)
    F=np.array([ff,ff.transpose(0,3,1,2),ff.transpose(0,2,3,1)])
    assert np.linalg.norm(F.sum(axis=0))<1.e-11
    return np.einsum('rabij,vcdij,uabcd->ruv',W.conj(),W,F,optimize=True).real/n
def cut_ggg(p,k,l):
    """g(k)g(l) -> g(p3)g(p4). Includes 1/2 for identical intermediate gluons."""
    d=p.shape[1]
    G=matrices(d)
    i,j,a,b=p
    I,J=[slash(G,u) for u in (i,j)]
    E,F,C,D=map(pol,(a,b,k,l))
    B=np.array([[J@adj(G,M(G,i,j,a,e,b,f))@I for f in F] for e in E])
    L=np.array([[M(G,i,j,k,c,l,h) for h in D] for c in C])
    R=np.array([M4([a,b,-k,-l],w) for w in product(E,F,C,D)]).reshape((d-2,)*4+(3,))
    out=np.einsum('efrmij,efch u,chvmji,m->ruv',B,R,L,-eta(d),optimize=True).real
    return out*4/(len(G[0])*64)
def overlap(G,p,A,B):
    """Against 4-quark Born. A[mu,...] and B[...] have spin-summed ends."""
    i,j,m,r=p
    d=len(i)
    born=adj(G,H(G,i,j,m+r))/sq(m+r)
    x1=adj(G,H(G,i,r,m+j))/sq(m+j)
    x2=adj(G,H(G,m,j,i+r))/sq(i+r)
    sw=adj(G,H(G,m,r,i+j))/sq(i+j)
    w=np.einsum('i,j->ij',-eta(d),eta(d))
    # axes (mu, born, spin, spin)
    A=A[:,None]
    T=G[None,:]
    U,V=A@T,B@T
    R=[tr(A@born)*tr(V),tr(U@B@x1),tr(A@x2@V),tr(U)*tr(B@sw)]
    return np.einsum('ij,kij->k',w,np.array(R).real)/16

def cut_pairs(p,k,l):
    d=p.shape[1]
    G=matrices(d)
    a,b,c,e,K,L=[slash(G,x) for x in [*p,k,l]]
    i,j,m,r=p
    born=H(G,i,j,m+r)/sq(m+r)
    out=np.zeros((4,4))
    u=H(G,i,l,k+j)/sq(k+j)
    v=H(G,k,j,i+l)/sq(i+l)
    for beta,g in enumerate(G):
        # sum over t-channel quark annihilation (k,l) -> i,j (primary)
        A=K@H(G,k,l,m+r)[:,beta]@L/sq(m+r)
        B=c@g@e
        w=eta(d)[beta]
        X=sum(z*a@h@A@h@b for h,z in zip(G,eta(d)))
        out[0]-=w*overlap(G,p,X,B)/sq(i-k)
        # secondary t-channel (k,l) -> m,r and s-channel (any flavor)
        A=a@born[:,beta]@b
        Y=sum(z*c@h@K@g@L@h@e for h,z in zip(G,eta(d)))
        Z=sum(z*(c@h@e)*tr(L@h@K@g) for h,z in zip(G,eta(d)))
        out[1]-=w*overlap(G,p,A,Y)/sq(m-k)
        out[2]+=w*overlap(G,p,A,Z)/sq(m+r)
        # primary exchange pair annihilates into the secondary pair
        C=sum(z*a@(u[:,x]@L@g@K@h+h@L@g@K@v[:,x])@b for x,(h,z) in enumerate(zip(G,eta(d))))
        out[3]-=w*overlap(G,p,C,B)/sq(m+r)
    return out
def cut_gg_to_QQ(p,k,l):
    d=p.shape[1]
    G=matrices(d)
    a,b,c,e=[slash(G,x) for x in p]
    i,j,m,r=p
    out=np.zeros((2,2,4))
    for x,y in product(pol(k),pol(l)):
        A=a@M(G,i,j,k,x,l,y)@b
        B=c@M(G,m,r,-k,x,-l,y,False)@e
        for v,u in product(range(2),repeat=2):
            out[v,u]+=overlap(G,p,A[v],B[u])/2
    return out
@lru_cache(None)
def more_col(n):
    T=gen(n)
    w=T[:,None]@T[None,:]
    W=np.array([w,w.swapaxes(0,1)])
    # Paired open lines before closing on the 4-quark Born.
    def close(A,B,factor=1.):
        L=A[...,None,:,:]@T
        R=B[...,None,:,:]@T
        direct=np.trace(L,axis1=-2,axis2=-1)*np.trace(R,axis1=-2,axis2=-1)
        exchange=np.trace(L@R,axis1=-2,axis2=-1)
        return np.array([(direct*factor).sum(),(exchange*factor).sum()]).real/n
    D=close(w,w)
    E=close(w,w.swapaxes(0,1))
    F=close(T[None,:],T[:,None]@T[None,:]@T[:,None])
    Z=close(T[None,:],T[:,None],np.trace(w,axis1=-2,axis2=-1)[...,None])
    gg=np.array([[close(v,u) for u in W] for v in W])
    return D,E,F,Z,gg
def to4(s,col):
    D,X=col
    return s[0]*D,-(s[1]+s[2])*X
def cut_qqbar_gg(p,k,l):
    """q(k) qbar(l) -> primary qqbar. Photon still lies on open line."""
    i,j,a,b=p
    d=len(i)
    G=matrices(d)
    I,J,K,L=[slash(G,x) for x in (i,j,k,l)]
    out=np.zeros((2,2))
    for e,f in product(pol(a),pol(b)):
        B=J@adj(G,M(G,i,j,a,e,b,f))@I
        V=K@M(G,k,l,a,e,b,f)@L
        U=sum(z*h@V@h for h,z in zip(G,eta(d)))
        out+=np.einsum('rmij,vmji,m->rv',B,U,-eta(d)).real
    return -out*4/(len(G[0])*32*sq(i-k))

def vertex(a,e,b,f):
    # full Lorentz tensor, also for off-shell or non-transverse subcurrents
    return dot(e,f)*(a-b)+dot(e,a+2*b)*f-dot(f,b+2*a)*e
def emit(G,p,v,internal=-1):
    """Emission from an open quark line with no photon, ordered polarizations.
    Gluons may branch through 3/4 vertices except at a designated internal leg.
    """
    if len(v)==1:return slash(G,v[0][1])
    (a,e),(b,f)=v[:2]
    E,F=slash(G,e),slash(G,f)
    A=E@prop(G,p+a)
    if len(v)==2:
        AB=A@F
        if internal<0:AB-=slash(G,vertex(a,e,b,f))/sq(a+b)
        return AB
    c,g=v[2]
    C=slash(G,g)
    B=prop(G,p+a+b)@C
    ABC=A@F@B
    if internal not in (0,1):
        u=-vertex(a,e,b,f)/sq(a+b)
        ABC+=slash(G,u)@B
    if internal not in (1,2):
        w=-vertex(b,f,c,g)/sq(b+c)
        ABC+=A@slash(G,w)
    if internal<0:
        r=2*dot(e,g)*f-dot(e,f)*g-dot(f,g)*e-vertex(a+b,u,c,g)-vertex(a,e,b+c,w)
        ABC+=slash(G,r)/sq(a+b+c)
    return ABC
def one(G,k,l,e,r):
    return slash(G,e)@prop(G,k+l)@G+G@prop(G,-r-l)@slash(G,e)
def quark5(G,i,j,m,r,a,e):
    """Open trees q(i) qbar(j) Q(m) Qbar(r) g(a) with four words.
    Each returns two chains, ordered from external q to external anti-q.
    """
    K,P=m+r,i+j
    b=np.eye(len(i))
    for x,z in enumerate(eta(len(i))):
        # central three-gluon diagram absorbed into the first line
        for y,v in enumerate([[(K,b[x]),(a,e)],[(a,e),(K,b[x])]]):
            yield y,emit(G,i,v),z*slash(G,b[x])/sq(K)
        for y,v in enumerate([[(P,b[x]),(a,e)],[(a,e),(P,b[x])]]):
            yield y+2,z*slash(G,b[x])/sq(P),emit(G,m,v,0)
def cut_13q(p,k,l):
    i,j,m,r=p
    d=len(i)
    G=matrices(d)
    I,J,P,R,K=[slash(G,x) for x in (*p,k)]
    out=np.zeros((4,4))
    for e in pol(l):
        H=K@one(G,k,l,e,j)@J
        for y,U,V in quark5(G,i,-k,m,r,-l,e):
            out[y]-=overlap(G,p,I@U@H,P@V@R)
    return out
def cut_13g(p,k,l):
    i,j,a,b=p
    d=len(i)
    G=matrices(d)
    I,J,K=[slash(G,x) for x in (i,j,k)]
    out=np.zeros((2,6))
    for e,f in product(pol(a),pol(b)):
        B=J@adj(G,M(G,i,j,a,e,b,f))@I
        for c in pol(l):
            A=K@one(G,k,l,c,j)
            R=np.array([emit(G,i,v) for v in permutations([(a,e),(b,f),(-l,c)])])
            out-=np.einsum('rmij,ujk,mki,m->ru',B,R,A,-eta(d),optimize=True).real
    return out*4/(len(G[0])*32)
def cut_7g(p,k,l):
    i,j,a,b=p
    d=len(i)
    G=matrices(d)
    I,J,K,L=[slash(G,x) for x in (i,j,k,l)]
    out=np.zeros((2,4))
    for e in pol(a):
        amps=list(quark5(G,i,-k,-l,j,a,e))
        for f in pol(b):
            B=J@adj(G,M(G,i,j,a,e,b,f))@I
            H=K@one(G,k,b,f,l)@L
            for y,U,V in amps:
                out[:,y]-=np.einsum('rmij,mji,m->r',B,U@H@V,-eta(d)).real
    return out*4/(len(G[0])*32)
def cut_15q(p,k,l):
    i,j,m,r=p
    d=len(i)
    G=matrices(d)
    I,J,P,R,K,L=[slash(G,x) for x in (*p,k,l)]
    out=np.zeros((6,4))
    H=K@G@L
    s,t,u=i-k,j-l,m+r
    for x,y in product(np.eye(d),repeat=2):
        z=dot(x,x)*dot(y,y)
        X,Y=slash(G,x),slash(G,y)
        for o,side in enumerate((1,-1)):
            # central U ordered t,u, then u,t. Three-gluon attached here.
            U=emit(G,i,[(t,x),(u,y)][::side])
            out[o]-=z*overlap(G,p,I@U@H@X@J,P@Y@R)/(sq(t)*sq(u))
            V=emit(G,-l,[(s,x),(u,y)][::side],0)
            out[2+o]-=z*overlap(G,p,I@X@H@V@J,P@Y@R)/(sq(s)*sq(u))
            W=emit(G,m,[(s,x),(t,y)][::side],0)
            out[4+o]-=z*overlap(G,p,I@X@H@Y@J,P@W@R)/(sq(s)*sq(t))
    return out
def configs():
    """Every splitting of the two external gluons across two V-connected lines."""
    for n in (0,1,2):
        for A in combinations(range(2),n):
            B=tuple(z for z in range(2) if z not in A)
            for a in permutations(A+(2,)):
                for b in permutations(B+(2,)):
                    yield a,b
def cut_15g(p,k,l):
    i,j,a,b=p
    d=len(i)
    G=matrices(d)
    I,J,K,L=[slash(G,x) for x in (i,j,k,l)]
    H=K@G@L
    conf=list(configs())
    out=np.zeros((2,len(conf)))
    for e,f in product(pol(a),pol(b)):
        B=J@adj(G,M(G,i,j,a,e,b,f))@I
        for y,(u,v) in enumerate(conf):
            q=j-l+int(0 in v)*a+int(1 in v)*b
            C=np.zeros_like(H)
            for x,z in zip(np.eye(d),eta(d)):
                legs=[(a,e),(b,f),(q,x)]
                U=emit(G,i,[legs[r] for r in u])
                legs[2]=(-q,x)
                V=emit(G,-l,[legs[r] for r in v],v.index(2))
                C+=z*U@H@V
            out[:,y]-=np.einsum('rmij,mji,m->r',B,C,-eta(d)).real/sq(q)
    return out*4/(len(G[0])*32)
@lru_cache(None)
def col_multi(n):
    T=gen(n)
    w=T[:,None]@T[None,:]
    W=np.array([w,w.swapaxes(0,1)])
    def close(orders):
        tri=[T[:,None,None],T[None,:,None],T[None,None,:]]
        res=[]
        for o in orders:
            V=tri[o[0]]@tri[o[1]]@tri[o[2]]@tri[o[3]]
            res.append(np.einsum('rabij,abcij->r',W.conj(),V).real/n)
        return np.array(res).T
    qg=close([o+(2,) for o in permutations(range(3))])
    q4=close([(2,0,1,2),(0,2,1,2),(2,1,2,0),(2,1,0,2)])
    all4=close([a+b for a,b in configs()])
    return qg,q4,all4
def more(ch,p,A,k,l):
    if A==14:
        p=p[[1,0,3,2]] if ch=='q' else p[[1,0,2,3]]
        A=13
    if A==11:
        p=p[[0,1,3,2]]
        A=7
    func={('q',13):cut_13q,('g',13):cut_13g,('g',7):cut_7g,('q',15):cut_15q,('g',15):cut_15g}[ch,A]
    o=(func(p,k,l)+func(p,l,k))/2
    for n in [2,3,4]:
        if ch=='q':
            D,E,F,Z,gg=more_col(n)
            f=(n*n-1)/(2*n)
            U=2*f*Z
            weights=[U,F,D,E] if A==13 else [F,U,U,F,D,E]
            direct,x=np.sum([to4(v,w) for v,w in zip(o,weights)],axis=0)
            yield [x,direct,0.,o[-2:,3].sum()/16]
        if ch=='g':
            W=col_multi(n)[{13:0,7:1,15:2}[A]]
            yield [(W*o).sum(),0.,0.,0.]
def rhs(ch,p,A,k,l):
    if A.bit_count()>=3:
        yield from more(ch,p,A,k,l)
        return
    def average(func,*args):
        return (func(p,k,l,*args)+func(p,l,k,*args))/2
    if ch=='q':
        if A in (6,10):
            p=p[[1,0,3,2]]
            A=15-A
        if A in (5,9):o=average(cut_qq,A==9)
        if A in (3,12):u=average(cut_pairs)
        if A==12:g=cut_gg_to_QQ(p,k,l)
        for n in [2,3,4]:
            D,E,F,Z,gg=more_col(n)
            if A in [5,9]:
                direct,x=to4(o,D if A==5 else E)
                act=[x,direct,0.,o[3]/16]
            if A==3:
                direct,x=to4(u[0],F)
                act=[x,direct,0.,0.]
            if A==12:
                direct,x=to4(u[1]+u[3],F)
                bubble,y=to4(u[2],Z)
                glu,xx=np.sum([to4(g[i,j],gg[i,j]) for i,j in product(range(2),repeat=2)],axis=0)
                act=[xx+x,direct+glu+y,bubble,g[:,:,3].sum()/16]
            yield act
    if ch=='g':
        if A in (6,10):
            p=p[[1,0,2,3]]
            A-=1
        if A==9:
            p=p[[0,1,3,2]]
            A=5
        if A==5:o=average(cut_qg)
        if A==3:t=average(cut_qqbar_gg)
        if A==12:g=cut_ggg(p,k,l);z=average(cut_ggq)
        for n in [2,3,4]:
            qg,ggq=gcol(n)
            if A==5:act=[(qg*o).sum(),0.]
            if A==3:act=[(ggq[1]*t).sum(),0.]
            if A==12:act=[(fourcol(n)*g).sum()+(z[1]*ggq[1]).sum(),(z[0]*ggq[0]).sum()]
            yield [*act,0.,0.]

def ward_checks(p,seed):
    """On-shell Ward identities of representative spin currents."""
    d=p.shape[1]
    G=matrices(d)
    i,j,a,b=p
    k,l=sample(p,12,seed)
    x=[a,b,-k,-l]
    y=[pol(t)[0] for t in x]
    norm=np.linalg.norm
    w4=max(np.ptp(M4(x,y[:h]+[x[h]/x[h][0]]+y[h+1:])) for h in range(4))
    w4/=max(1,norm(M4(x,y)))
    r={'qqgg_photon':ward(G,i,j,a,b),'qqgg':ward(G,-l,-k,a,b,False),'gggg':w4}
    k,l=sample(p,13,seed)
    def radiation(vec):
        out=np.zeros((4,len(G[0])**2,len(G[0])**2),complex)
        for t,U,V in quark5(G,i,-k,a,b,-l,vec):
            L=slash(G,i)@U@slash(G,k)
            R=slash(G,a)@V@slash(G,b)
            out[t]+=np.outer(L.ravel(),R.ravel())
        # C1-C2+C3-C4=0 by invariance of sum(T^a tensor T^a)
        return out[:3]+np.array([1,-1,1])[:,None,None]*out[3]
    r['qqQQg']=norm(radiation(l/l[0]))/norm(radiation(pol(l)[0]))
    v=[a,b,-l]
    P=[pol(t)[0] for t in v]
    def gluons(polars):
        return np.array([slash(G,i)@emit(G,i,w)@slash(G,k)
                         for w in permutations(list(zip(v,polars)))])
    r['qqggg']=max(norm(gluons(P[:h]+[v[h]/v[h][0]]+P[h+1:])) for h in range(3))/norm(gluons(P))
    return r

def compare(rows,ch,d,seed,A):
    p=point(d,seed)
    k,l=sample(p,A,seed)
    r=cut_tab(rows,p,A,k,l)
    t=np.array(list(rhs(ch,p,A,k,l)))
    b=np.array([basis(n) for n in [2,3,4]])
    u=np.array([b[:,:3]@r[:3],b[:,3:5]@r[3:5],b[:,5]*r[5],[r[6]]*3]).T
    err=np.max(np.abs(u-t)/np.maximum(1,np.abs(t)))
    # Optional inversion is less well conditioned than a direct comparison.
    v=np.r_[np.linalg.solve(b[:,:3],t[:,0]),np.linalg.lstsq(b[:,3:5],t[:,1],rcond=None)[0],
            t[1,2]/b[1,5],t[1,3]]
    color_err=np.max(np.abs(v-r)/np.maximum(1,np.abs(v)))
    return {'seed':seed,'D':d,'mask':A,'k':k.tolist(),'table_labels':r.tolist(),
            'tree_by_N':t.tolist(),'error':err,'error_inverse_color':color_err}

def coverage(rows):
    masks=[set(y-x for x,y in combinations(ld,2) if (y-x).bit_count()>=2)
           for _,_,ld,_,_ in rows]
    assert all(masks)
    counts={str(m):sum(m in vals for vals in masks) for m in range(16) if m.bit_count()>=2}
    return {'row_count':len(rows),'term_count':sum(len(row[-1]) for row in rows),
            'covered_rows':sum(bool(z) for z in masks),'counts_by_mask':counts}

def digest(ch):
    with gzip.open(ROOT/('results/v4%s_kernel.json.gz'%ch),'rb') as src:
        return hashlib.sha256(src.read()).hexdigest()

def run(seeds,dims):
    report={'labels':LABELS,'N':[2,3,4],'columns':['nf0','nf1','nf2','S'],
            'seeds':seeds,'D':dims,'points':{},'kernels':{}}
    for seed in seeds:
        report['points'][str(seed)]={'p':point(4,seed).tolist(),
            'ward':{str(d):ward_checks(point(d,seed),seed) for d in dims}}
    for ch in 'qg':
        rows=table(ch)
        info=coverage(rows)
        info['sha256_decompressed']=digest(ch)
        tests=[]
        for seed,d in product(seeds,dims):
            data=[compare(rows,ch,d,seed,int(A)) for A,c in info['counts_by_mask'].items() if c]
            print(ch,'D',d,'seed',seed,'max',max(t['error'] for t in data),
                  'labels',max(t['error_inverse_color'] for t in data),flush=True)
            tests+=data
        info['tests']=tests
        info['max_error']=max(t['error'] for t in tests)
        info['max_error_inverse_color']=max(t['error_inverse_color'] for t in tests)
        report['kernels'][ch]=info
    return report

def validate(report):
    for ch,info in report['kernels'].items():
        assert info['sha256_decompressed']==digest(ch)
        assert info['covered_rows']==info['row_count']
        masks={int(k) for k,v in info['counts_by_mask'].items() if v}
        assert masks=={m for m in range(16) if m.bit_count()>=2}-(set() if ch=='g' else {7,11})
        todo=set(product(report['seeds'],report['D'],masks))
        for t in info['tests']:
            todo.remove((t['seed'],t['D'],t['mask']))
            assert t['error']<1e-8 and t['error_inverse_color']<1e-6,t
        assert not todo
    for rec in report['points'].values():
        for w in rec['ward'].values():
            assert max(w.values())<1.e-10,w

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true',help='one D=4 point, no output file')
    opt=parser.parse_args()
    data=run([21],[4]) if opt.quick else run([21,133],[4,6,8])
    validate(data)
    if not opt.quick:
        (ROOT/'results/v4test_cuts.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    main()
