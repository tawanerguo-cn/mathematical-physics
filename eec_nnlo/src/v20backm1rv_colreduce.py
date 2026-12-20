"""Integrate the rescaled loop coordinates. At most one eikonal remains.
A state (chain,J,nu,l) denotes Gamma(J-b) times the simplex integral
beta^nu U^(b-J) P^(-l). Chain entries (bit masks, increasing) give
P_i=S(m_i) if bit zero is present. Otherwise l=0."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(865)
from v20backm1rv_colsource import *
from itertools import combinations_with_replacement
from math import prod
def active(H):return len(cls(H)[0])if H[-1]&1 else 0
def shift(v,i,n=1):
    return v[:i]+(v[i]+n,)+v[i+1:]
def cut(v,i):return v[:i]+v[i+1:]
def inc(v,i,j):return shift(shift(v,i),j)
def cumulative(H):return tuple(m^H[0]for m in H)
@cache
def extra(H,r):
    # X powers of (F/X - U - P), with derivatives of Gamma(L-b).
    if not r:return (((0,)*len(H),Z,0,Q(1)),)
    k=active(H)
    out=defaultdict(Q)
    for i in range(k):
        for j in range(i+1,len(H)):
            m=H[i]^H[j]
            if m not in F1:continue
            s,p=F1[m]
            dr=1+int(j<k)
            if dr>r:continue
            # To account for 1/n!, divide by n after removing one factor.
            for v,x,n,q in extra(H,r-dr):
                out[inc(v,i,j),plus(x,p),n+1]-=s*q/(n+1)
    return tuple((*k,w)for k,w in out.items()if w)
@cache
def hom(k,h,j):
    if not j:return (((0,)*k,ONE),)
    c=ONE
    for i in range(j):c*=(-h-2*B-i)/Q(i+1)
    return tuple((a,c*Q(fac(j),prod(fac(i)for i in a)))
          for a in product(range(j+1),repeat=k)if sum(a)==j)
@cache
def poles(H,u):
    k=len(u)
    if not k:return ((cumulative(H),0,Z,Q(1)),)
    a=prod(fac(i)for i in u)
    out=[]
    for i,l,p,w in divdiff(H,u,tuple(range(k)),0):
        # P_j-P_i has opposite sign to lambda_i-lambda_j in divdiff.
        v=-sum(p[:2])-sum(p[4:]) # not necessarily number of differences
        w*=(-1)**(sum(u)+k-1-l)*a*fac(l)
        G=tuple(m^H[i]for m in H[k:])
        out.append((G,1+l,p,w))
    return tuple(out)
@cache0(8000)
def alpha(H,L,v,r):
    k=active(H);h=len(H)+sum(v)-2*L
    out={}
    for t in range(r+1):
        for a,g in hom(k,h,t):
            for d,p,n,x in extra(H,r-t):
                y=plus(v,d);u=plus(y[:k],a)
                J=L+n-k-sum(u)
                for G,l,q,w in poles(H,u):
                    add_frac(out,(G,J,y[k:],l),plus(p,q),g*(w*x))
    return tuple((key,p,f)for key,p,f in clean(out))
def integrate(H,tab):
    out={}
    for (c,L,v,r),p,w in clean(tab):
        for (G,J,n,l),q,x in alpha(H,L,v,r):
            add_frac(out,(c,G,J,n,l),plus(p,q),w*x)
    return out
def source(H,n=1016):
    R={}
    for i,j in batches():
        if j>n:break
        for h,I in readblock(i,j):
            if H!=h:continue
            for key,(p,w)in I.items():add_frac(R,key,p,w)
    return R
def group(nB,N=1016):
    out=defaultdict(dict)
    for i,j in batches():
        if j>N:break
        for H,V in readblock(i,j):
            if len(H)-active(H)!=nB:continue
            for k,(p,w)in V.items():add_frac(out[H],k,p,w)
    return out
def make(nB,N=1016,show=True):
    start=time.monotonic()
    T=group(nB,N);out=defaultdict(dict)
    if show:print('loaded',nB,{k:len(v)for k,v in T.items()},round(time.monotonic()-start,2),usage(),flush=True)
    for H in sorted(T):
        M=integrate(H,T.pop(H))
        for (c,G,J,v,l),(p,w)in M.items():
            add_frac(out[G],(c,J,v,l),p,w)
        if show:print(H,len(M),len(out),round(time.monotonic()-start,2),usage(),flush=True)
    return out
# Fractions in the six external factors with trivariate numerators
def scalar(x,p=Z):return p,x if hasattr(x,'terms')else ONE*x
def factor(p):return p,ONE
def mul(a,b):return plus(a[0],b[0]),a[1]*b[1]
def scale(a,x):return a[0],a[1]*x
def inv(a):
    p,q=a
    assert len(q)==1 and not any(q.degrees()),a
    return neg(p),ONE/next(q.terms())[1]
def add(a,b):
    p,q=a[0],b[0]
    r=tuple(map(min,p,q))
    return r,a[1]*mon(minus(p,r))+b[1]*mon(minus(q,r))
def addterm(out,k,a):
    p,w=a
    add_frac(out,k,p,w)
def rawsave(file,T):
    save_lines(file,payload(T))
def rawread(file):
    with gzip.open(file,'rt',encoding='utf8')as inp:
        for row in inp:
            H,P=json.loads(row)
            V={}
            for (c,L,v,r),p,w in P:
                V[c,L,tuple(v),r]=tuple(p),CTX.from_dict({tuple(j):Q(q)for j,q in w})
            yield tuple(H),V
def dst(nB):return DST/f'alpha{nB}.jsonl.gz'
if __name__=='__main__':
    import sys
    for n in map(int,sys.argv[1:]or (4,3,2)):
        rawsave(dst(n),make(n))
