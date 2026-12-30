"""Apply the endpoint Taylor recursion from the numerator side on a general ray."""
from collections import defaultdict
from v20rayform import Reduction,power,zero,join,Q,deg,pp,plus,Set,ring,fkey
from v20raypush import jump
from flint import fmpq_poly as Poly

def add(T,k,z):
    if not z:return
    if k in T:T[k]+=z
    else:T[k]=z

def bivariate(T,D,order):
    """Fix the energy gauge at one, then collect the two remaining powers.
    All non-coordinate denominators stay factored at their lowest powers.
    """
    if len(order)!=2 or len(T)<25:return T
    K=Set(D)
    axes=[K.lookup.get(fkey(ring().gens()[t])) for t in order]
    if None in axes:return T
    rest=[i for i in range(K.n)if i not in axes]
    lo=tuple(map(min,zip(*T)))
    P=[]
    for f in K.keys:
        y=defaultdict(int)
        for m,c in f:y[tuple(m[t]for t in order)]+=c
        terms=[(h,c)for h,c in y.items()if c]
        if not terms:return T
        P.append(terms)
    W=T
    while rest and W:
        i=min(rest,key=lambda j:(len(P[j]),max(k[j]for k in W)-lo[j]))
        rest.remove(i);terms=P[i]
        bins=defaultdict(dict)
        for k,v in W.items():bins[k[i]][k]=v
        for e in range(max(bins),lo[i],-1):
            block=bins.pop(e,{})
            for k,v in block.items():
                if not v:continue
                for (a,b),z in terms:
                    u=list(k);u[i]-=1
                    u[axes[0]]+=a;u[axes[1]]+=b
                    add(bins[e-1],tuple(u),v if z==1 else v*z)
        W={k:v for k,v in bins[lo[i]].items()if v}
        if len(W)>6*len(T):return T
    return W if len(W)<len(T)else T
def gauge(T,L):
    """Combine the remaining functions on ONE axis over a common denominator.
    The omitted projective energy is one. The penultimate IBP coefficients
    are still monomials in all roots, not yet recursively integrated.
    """
    if len(L.order)==3 and len(T)>75:return bivariate(T,L.outconn,L.order[1:])
    if len(L.order)!=2 or len(T)<20:return T
    K=Set(L.outconn);t=L.order[-1];axis=K.lookup.get(fkey(ring().gens()[t]))
    if axis is None:return T
    T={k:v for k,v in T.items()if v}
    if len(T)<20:return T
    lo=tuple(map(min,zip(*T)))
    P=[]
    for f in K.keys:
        p=Poly()
        for m,c in f:p[m[t]]+=c
        assert p
        P.append(p)
    n=max(sum((a-b)*p.degree()for a,b,p in zip(k,lo,P)) for k in T)
    if n+1>=len(T):return T
    powers={};out={}
    for k,x in T.items():
        a=k[axis]-lo[axis]
        p=Poly([1])
        for i,h in enumerate(k):
            if i==axis or h==lo[i]:continue
            j=h-lo[i]
            if (i,j)not in powers:powers[i,j]=P[i]**j
            p*=powers[i,j]
        for j,u in enumerate(p.coeffs()):
            if u:
                f=list(lo);f[axis]+=a+j
                add(out,tuple(f),x if u==1 else x*u)
    return {k:v for k,v in out.items()if v}

def fast(A,L,report=False,combine=True):
    cap=next(iter(A.values())).nrows();b=jump(1,cap)
    R=Reduction(L,cap-1)
    T=defaultdict(dict);W=defaultdict(dict);out={}
    end=[{},{}]
    if combine and len(L.order)==2:
        from v20jseven_split import split
        T=split(A,L,R,report)
    else:
        for v,t in A.items():
            for i,n,(c,p)in R.split(v):add(T[i,n],p,t*c)
    if report:print('left split',L.n,sum(map(len,T.values())),flush=True)
    def solve(t,m,M):
        z=t*Q(1,m);g=z
        if not M:return g
        for j in range(1,cap):
            z=b*z
            if not z:break
            z=z*M*Q(-1,m)
            if not z:break
            g=g+z
        return g
    while T:
        i,n=max(T,key=lambda q:abs(q[1]+1))
        items=T.pop((i,n))
        if combine:items=gauge(items,L)
        if n==-1:
            for p,y in items.items():
                if y:add(out,p,y*R.E[i])
            continue
        m=n+1
        terms=[]
        if i:
            assert n<-1
            factor,dp=power(R.delta[0,i],m)
        for j,M in enumerate(L.M):
            if i==j or not M:continue
            d=[0]*L.s;d[i]=m;d[j]=-1
            tmp=[]
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert n>=0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                tmp.append((a,u,-c,r))
            if tmp:terms.append((M,tmp))
        for p,y in items.items():
            if not y:continue
            g=solve(b*y,m,L.right if n>=0 else L.M[i])
            if not g:continue
            if i:add(end[0],plus(p,dp),-g*factor)
            elif n<0:add(W[0,-m,0],p,-g)
            else:add(W[1,m,0],p,g)
            for M,tmp in terms:
                z=g*M
                if not z:continue
                for a,u,c,r in tmp:add(T[a,u],plus(p,r),z*c)
    if report:print('left boundary',sum(map(len,W.values())),flush=True)
    while W:
        e,d,r=max(W,key=lambda a:(a[1],-a[2]))
        terms=W.pop((e,d,r))
        if r>=(L.r1 if e else L.r0) or r>=cap:continue
        if combine:terms=gauge(terms,L)
        X=-L.right if e else L.left
        ds={j:[power(R.delta[j,0],k if e else -k)for k in range(1,d+1)]for j in range(1,L.s)}
        for p,y in terms.items():
            if not y:continue
            if not d:
                for _ in range(r):y=b*y*X
                add(end[e],p,y)
                continue
            g=solve(y,d,-X)
            add(W[e,d,r+1],p,-g)
            for j in range(1,L.s):
                z=(b*g)*L.M[j]
                if not z:continue
                for k,(c,f)in enumerate(ds[j],1):add(W[e,d-k,r],plus(p,f),-z*c)
    for e,M in enumerate((R.H0,R.H1)):
        if M:
            for p,y in end[e].items():
                if y:add(out,p,y*M)
    R.frac.cache_clear()
    return gauge(out,L)if combine else {k:v for k,v in out.items()if v}

def validate():
    from v20rayform import Stage,Set,ring,fkey,eye,Mat
    from v20raypush import forward
    x,y,r=ring().gens()[:3];z=zero(2)
    n=Mat([[0,1],[0,0]]);q=Mat([[2,3],[4,1]])
    for M,H in [(n,n.transpose()),(q,z),(z,q),(q,n),(z,z)]:
        D={fkey(x):M,fkey(x+y):q,fkey(x+y+r):H-M-q,fkey(y):-H,fkey(r):z}
        L=Stage(D,(0,1));K=Set(D)
        L.outconn={fkey(y):None,fkey(r):None,fkey(y+r):None}
        L.out=zero(L.dim,1);L.E=eye(L.dim)
        A={}
        for i,(a,c,t) in enumerate([(-4,0,0),(0,-3,1),(1,-1,-1),(3,0,0),(0,-1,0),(-1,-1,-3),(0,1,1)]):
            g,p=K.product([(x,a),(x+y,c),(x+y+r,t),(y,-1-a-c-t)])
            A[p]=Mat([[1+i+j,2-i*j]for j in range(9)])*g
        w=fast(A,L,combine=False);v=forward(A,L)
        assert w==v,(M,H)
    A={}
    for i in range(6):
        for j in range(7):
            for k in range(4):
                g,p=K.product([(x,i),(x+y,j-2),(x+y+r,k-2),(y,-1-i-j-k)])
                A[p]=Mat([[i+2,j-7],[k+1,i*j]])*g
    B=bivariate(A,D,(0,1))
    assert len(B)<len(A)
    def evaluate(T,op,values):
        f=[sum(c*Q(values[0])**m[0]*Q(values[1])**m[1]for m,c in k)for k in Set(op).keys]
        Z=next(iter(T.values()))
        result=zero(Z.nrows(),Z.ncols())
        for q,z in T.items():
            d=Q(1)
            for g,n in zip(f,q):d*=g**n
            result+=z*d
        return result
    w=fast(A,L,combine=True)
    v=forward(A,L)
    for pt in ((2,3),(7,1),(Q(3,5),Q(2,7))):
        assert evaluate(A,D,pt)==evaluate(B,D,pt)
        assert evaluate(w,L.outconn,pt)==evaluate(v,L.outconn,pt)
    return True
if __name__=='__main__':print(validate())

