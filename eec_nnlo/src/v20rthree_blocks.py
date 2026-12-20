"""Bound memory in a pole step by grouping terms with common untouched factors."""
from operator import itemgetter
from itertools import combinations
from v20rhard_compact import tight,shrink
from v20jthirteen_fast import combine_axis
import v20rhard_fast as F


def relation(R):
    """Produce lattice directions U,V for a nontrivial identity X^U+X^V=1.
    If two positive root distances are a and c, these monomials are
    a/c and (c-a)/c. A gauge unit is allowed in either denominator."""
    out=[]
    for i,j in combinations(range(1,R.s),2):
        x,a=R.delta[0,i]
        y,c=R.delta[0,j]
        z,d=R.delta[i,j]
        if z<0:
            x,y=y,x
            a,c=c,a
            z=-z
        if not x==y==z==1:
            continue
        u=tuple(r-s for r,s in zip(a,c))
        v=tuple(r-s for r,s in zip(d,c))
        # R.delta[i,j] is the difference of the two positive distance
        # monomials. Test polynomial equality without choosing test points.
        powers=[(max(t,k,0),min(t,k,0)) for t,k in zip(u,v)]
        shift=[-k for t,k in powers]
        f=tuple(F.pp(k)for k in R.y.keys)
        def pol(t):
            y=F.ring().constant(1)
            for g,n,m in zip(f,t,shift):
                if m+n:
                    y*=g**(m+n)
            return y
        assert pol(u)+pol(v)==pol([0]*len(v)),(i,j,u,v)
        pairs=[(abs(u[k])+abs(v[h]),k,h) for k,h in combinations(range(len(u)),2)
               if abs(u[k]*v[h]-u[h]*v[k])==1]
        if not pairs:
            continue
        _,k,h=min(pairs)
        out.append((u,v,k,h))
    return out


def lattice(B,rel,combine=combine_axis):
    """Project exponent vectors onto each two-dimensional relation plane.
    The two chosen coordinates form a unimodular minor, so both maps are
    integral and inverses even on negative powers."""
    u,v,k,h=rel
    n=len(u)
    det=u[k]*v[h]-u[h]*v[k]
    w=[(i,a,b)for i,(a,b) in enumerate(zip(u,v)) if a or b]
    C={}
    for x,M in B.items():
        a=(v[h]*x[k]-v[k]*x[h])*det
        b=(u[k]*x[h]-u[h]*x[k])*det
        y=list(x)
        for j,c,d in w:
            y[j]-=a*c+b*d
        y[k]=a
        y[h]=b
        C[tuple(y)]=M
    X=combine(C,(n,k,h))
    if len(X)>=len(B):
        return B
    A={}
    for x,M in X.items():
        a,b=x[k],x[h]
        y=list(x)
        y[k]=y[h]=0
        for j,c,d in w:
            y[j]+=a*c+b*d
        A[tuple(y)]=M
    return A


def bucket(tab,L,N,nc,show=False,limit=5300000):
    cap=(N+1)*nc*L.n
    if len(tab)*cap<min(85000,limit//50) or L.s<=2 or len(L.order)<3:
        return tight(tab,L,N,nc,show)
    R=F.Reduction(L,N)
    # The rational first coefficients and root differences span all exponents
    # on the axes changed by a partial fraction or a power reduction. Sorting
    # by the other axes keeps cancellation local within each block.
    active=set(j for u,k in [*R.powers,*R.delta.values()]for j,v in enumerate(k)if v)
    fixed=tuple(i for i,j in R.hold if j not in active)
    axes=fixed+tuple(i for i,j in R.hold if j in active)+tuple(i for i in R.act if i is not None)
    keys=sorted(tab,key=itemgetter(*axes)) if axes else list(tab)
    sizes={}
    pieces=[]
    block={}
    size=0
    for k in keys:
        t=tuple(k[i] if i is not None else 0 for i in R.act)
        if t not in sizes:
            sizes[t]=len(R.frac(t))
        m=cap*sizes[t]
        if block and size+m>limit:
            pieces.append(block)
            block={}
            size=0
        block[k]=tab[k]
        size+=m
    if block:
        pieces.append(block)
    R.frac.cache_clear()
    rels=relation(R)
    def compress(B,keys,d):
        for rel in rels:
            if len(B)>180:
                B=lattice(B,rel)
        return shrink(B,keys,d)
    if len(pieces)==1 and not rels:
        return tight(tab,L,N,nc,show)
    if show:
        print("buckets",L.j,len(pieces),len(fixed),max(map(len,pieces)),flush=True)
    result={}
    peak=0
    for i,part in enumerate(pieces):
        B,n=F.transfer(part,L,N,nc,False,compress)
        for k,v in B.items():
            F.add0(result,k,v)
        if n>peak:
            peak=n
        if show and (i+1)%8==0:
            print("bucket",i+1,len(pieces),len(result),flush=True)
    out={k:v for k,v in result.items()if v}
    if len(out)>200:
        out=compress(out,F.Set(L.outconn).keys,len(L.order)-1)
    return out,peak
