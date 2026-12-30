"""Exact ordinary-region x^n coefficients of individual connected RR groups.
Shifts are b=-epsilon. No G_3, external x or z factors are included.
"""
from v20rhard import *
from v20input import getlines
from v20rayaudit import audit
from v15kernel import det
from itertools import product
from flint import fmpq_poly as Poly
from math import comb
ZERO=(0,)*10
EDGES=tuple(combinations(range(5),2))
def data(ids):
    idx=set(ids)
    for i,(e,rows0)in enumerate(getlines('RR')):
        if i in idx:
            yield i,tuple(e),rows0
            idx.remove(i)
            if not idx:return
def split_source(p,n):
    T=defaultdict(dict)
    for a,c in p.terms():
        a=tuple(map(int,a))
        T[a[n:]][a[:n]+(0,)*(12-n)]=c
    return {k:ring().from_dict(v)for k,v in T.items()}
def scaled(e,gauge=4,needV=True):
    """R-scaled K factors including the ten original sources."""
    masks=tuple(sorted(set(e)));n=2+len(masks)
    Z=Ctx.get(tuple('p'+str(j)for j in range(n))+tuple('z'+str(j)for j in range(10)))
    g=Z.gens();o=Z.constant(1)
    legs=[i for i in range(2,5)if i!=gauge]
    r=dict(zip(legs,g));r[gauge]=o
    R=sum(r.values());t=dict(zip(masks,g[2:]))
    names={(i,j):g[n+l]+sum(t[k]for k in t if k>>i&1 and k>>j&1)for l,(i,j)in enumerate(EDGES)}
    def w(i,j):return names[min(i,j),max(i,j)]if i!=j else 0
    A,B=[R+sum(r[i]*w(a,i)for i in r)for a in (0,1)]
    D=sum(r[i]*prod(1+w(i,j)for j in r if j!=i)for i in r)
    if needV:
        M=[[(R+sum(r[k]*w(i,k)for k in r)if i==j else -r[j]*w(i,j))for j in r]for i in r]
        V=det([row+[w(0,i)]for i,row in zip(r,M)]+[[-r[j]*w(1,j)for j in r]+[w(0,1)]])
    else:V=o
    return tuple(split_source(P,n)for P in(A,B,D,V))
def parts(m):
    return product(*(range(k+1)for k in m))
def sub(m,q):return tuple(u-v for u,v in zip(m,q))
def falling(a,b,l):
    return prod((Poly([a-j,b])for j in range(l)),start=Poly([1]))
def numerator(e,rows0,n,gauge=4):
    """Taylor/detector power triples times a polynomial in energy and masses."""
    assert isinstance(n,int) and n>=0
    A,B,D,V=scaled(e,gauge,n>0)
    one=ring().constant(1);z=ring().constant(0)
    norm=prod(factorial(k-1)for k in Counter(e).values())
    T=defaultdict(Poly)
    for c,j,m,p,q in rows0:
        m=tuple(map(int,m))
        assert sum(m)==len(e)-2
        if m[0]<=n:T[m]+=Poly([0]*j+[Q(p,q)])
    def der(P):
        @lru_cache(None)
        def rec(m,l):
            if not l:return one if not any(m)else z
            if l==1:return P.get(m,z)if any(m)else z
            return sum((rec(sub(m,q),l-1)*v for q,v in P.items()if any(q)and all(a>=b for a,b in zip(m,q))),z)
        return rec
    Vd,Dd=der(V),der(D)
    @lru_cache(None)
    def vcoeff(m):
        return sum((comb(n,l)*V.get(ZERO,z)**(n-l)*Vd(m,l)for l in range(min(n,sum(m))+1)),z)
    @lru_cache(None)
    def ab(m,a):
        I=[1,2,3]if a==0 else [4,5,6]
        k=sum(m[i]for i in I)
        L=A if a==0 else B
        P=prod((L[tuple(int(j==i)for j in range(10))]**m[i]for i in I if m[i]),start=one)
        return k,P,falling(-3-n,-2,k)/prod(factorial(m[i])for i in I)
    pref=falling(-3,-2,n)/factorial(n)/norm
    out=defaultdict(Poly)
    for m,b0 in T.items():
        base=pref*b0*((-1)**sum(m))*prod(factorial(j)for j in m)
        for q in parts(m):
            if q[0]!=m[0]:continue
            v=vcoeff(q)
            if not v:continue
            res=sub(m,q);d=(0,)*7+res[7:];tot=sum(d)
            a,pa,ca=ab(res,0);b,pb,cb=ab(res,1)
            for l in range((tot+1)//2,tot+1):
                pd=Dd(d,l)
                if not pd:continue
                co=base*ca*cb*falling(-1-n,-1,l)/factorial(l)
                for u,c in (v*pa*pb*pd).terms():
                    out[(3+n+a,3+n+b,1+n+l),tuple(map(int,u[:len(set(e))+2]))]+=co*c
    return {k:v for k,v in out.items()if v}
class Ordinary:
    def __init__(self,e,gauge=4,full=False):
        self.e=e;self.gauge=gauge;self.full=full
        self.s,self.p,self.h=group(e);self.masks=sorted(set(e))
        C=self.C=chart(e,gauge,full=full)
        self.active=C['active'];self.g=ring().gens()
        self.axes={j:self.g[i]for i,j in enumerate(C['keys'],2)}
        R,A,B,D,H=self.forms=C['factors']
        twists=[(R,2),(A,-2),(B,-2),(D,-1),(H,0),(self.g[0],1),(self.g[1],1)]
        U={}
        for p,s in twists:expand(U,p,identity(1),s)
        for v in self.axes.values():expand(U,v,sparse(1))
        self.D={k:exact(v)for k,v in U.items()}
        self.K=Set(self.D)
        self.unit={f:self.K.product([(P,1)])for f,P in enumerate([*self.forms,*self.g[:2],*self.axes.values()])}
        self.pos={v:k for k,v in enumerate(self.axes,7)}
        self.count=Counter(e)
    def weight(self,v,a,b,d):
        k={i:self.count[i]+j for i,j in zip(self.masks,v[2:])}
        powers=[4,-a,-b,-d,0,*v[:2]]+[0]*len(self.axes)
        coeff=Q(1);pole=0;den=Poly([1])
        for i in self.p+self.h+(self.s if self.full else ()):
            powers[self.pos[i]]=k[i]-1
            if i not in self.h:powers[4]+=k[i]
        if not self.full:
            for i in self.s:
                t,=vset(i)
                if t!=self.gauge:powers[5+self.C['legs'].index(t)]-=k[i]
                coeff*=factorial(k[i]-1)
            for u,c in ((1,a),(2,b)):
                m=sum(k[i]for i in self.s if i&3==u)
                powers[u]+=m
                for h in range(1,m+1):
                    if h==c:coeff/=2;pole+=1
                    else:den*=Poly([c-h,2])
            if 0 in self.axes:
                joint=sum(k[i]for i in self.s if i&3==3)
                coeff/=factorial(joint-1)
                powers[4]+=joint;powers[self.pos[0]]=joint-1
        val=self.K.one
        for i,u in enumerate(powers):
            if u:val=mul(val,power(self.unit[i],u))
        return val[1],coeff*val[0],den,pole
    def expression(self,T):
        B=defaultdict(Rat);shift=0
        for ((a,b,d),v),p in T.items():
            key,c,den,pole=self.weight(v,a,b,d)
            shift=max(shift,pole)
            B[key]+=Rat([0]*(2-pole)+list((p*c).coeffs()))/Rat(den.coeffs())
        E={k:Poly(v.coeffs()[2-shift:])for k,v in B.items()if v}
        return E,shift
def solve(i,e,rows0,n,col=None,gauge=4,full=False,top=0,show=False,order=None):
    ctx.cap=max(ctx.cap,18,top+14)
    if col is None:col,={q[0]for q in rows0}
    L=[q for q in rows0 if q[0]==col]
    assert L and 3 not in e
    T=numerator(e,L,n,gauge)
    O=Ordinary(e,gauge,full)
    E,s=O.expression(T)
    if order is None:
        opt,stats=fullorder(O.C['polys'],O.active)
        if not opt or opt[0]:raise NotImplementedError((i,e,stats,opt))
        order=opt[3]
    order=tuple(order)
    assert sorted(order)==list(O.active)
    d=len(order);N=d+s+top
    rays=audit(O.D,E,O.active,False)if E else []
    un=[(x,y,z)for x,y,z in rays if not y and z<=0]
    if show:print('start',i,col,n,len(T),len(E),order,'bad',un,flush=True)
    if un:raise ArithmeticError((i,'zero slope',un))
    assert N<=8,'v20mzv is implemented through weight eight'
    V=action(O.D,vectors(E,N),order,mzv(N),N,show)
    return dict(i=i,e=e,n=n,c=col,records=len(L),nonzero=sum(int(q[2][0])<=n for q in L),
                gauge=gauge,retain_singletons=full,order=order,source_monomials=len(T),keys=len(E),
                poles_removed=s,ray_count=len(rays),unregulated=un,
                b={str(t-d-s):str(sy.expand(v))for t,v in enumerate(V)if sy.expand(v)})
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]);ids=list(map(int,sys.argv[2:]))
    for i,e,L in data(ids):
        print(solve(i,e,L,n,show=True),flush=True)
