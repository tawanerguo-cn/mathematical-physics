"""Sparse polynomial collection for high-rank box numerators."""
from v20rvjet_bpent import *
from flint import fmpq_mpoly_ctx as ring
C=ring.get(('t','z','b'))
t0,z0,b0=C.gens()
A=ring.get(('t','r','z','s','v','w','b'))
maps=(t0,1-t0,z0,1-z0,1-t0*z0,1-t0+t0*z0,b0)
n0=(0,)*6
@lru_cache(None)
def mono(p):
    return prod((a**n for a,n in zip(maps,p)if n),start=C.constant(1))
def recenter(L):
    # L: list of (powers, coefficient in Q[[b]]).
    a=tuple(map(min,zip(*(p for p,x in L))))
    D={}
    for p,x in L:
        q=tuple(i-j for i,j in zip(p,a))
        for k,v in enumerate(x.coeffs()):
            if v:D[q+(k,)]=v
    return a,A.from_dict(D).compose(*maps)
def mergepoly(L):
    a=tuple(map(min,zip(*(p for p,x in L))))
    return a,sum((mono(tuple(i-j for i,j in zip(p,a)))*x for p,x in L),C.constant(0))
def unpoly(a,W):
    L=defaultdict(lambda:[Q(0)]*NQ)
    for (t,z,b),v in W.terms():
        if b<NQ:L[t,z][b]=v
    for (t,z),v in L.items():yield add(a,(t,0,z,0,0,0)),Series(v,prec=NQ)
def convert(M):
    by=defaultdict(list)
    for (slot,delta),w in M.items():
        if w.length():by[slot].append((delta,w))
    return [(i,*recenter(U))for i,U in by.items()]
class PolyBox(FastBox):
    @lru_cache(None)
    def poly0(self,p,k):return convert(self.reduce(0,p,k))
    def clear(self):
        super().clear()
        self.poly0.cache_clear()
def polyzero(E,T):
    t=time.time()
    Y=defaultdict(list)
    # Expand (1-u) once in order to group many coincident u propagators.
    W=defaultdict(list)
    for (p,k,g),x in compress(T,0).items():W[p[6:],k,g].append((p[:6],x))
    for (p,k,g),L in W.items():
        a,M=recenter(L)
        for slot,delta,w in E.poly0(p,k//4):
            Y[slot*4+k%4,g].append((add(a,delta),M*w))
    Z={}
    for (k,g),L in Y.items():
        for a,M in unpoly(*mergepoly(L)):Z[a,k,g]=M
    print('sparse',summary(Z),time.time()-t,flush=True)
    return Z
@lru_cache(None)
def splitpoly(a,c,v,w):
    D=defaultdict(list)
    for (i,n,p),g in divide(1,(a,c,v,w)).items():
        D[i,n].append((p,C.constant(g*sign(c+v))))
    return [(k,*tmerge(L))for k,L in D.items()]
@lru_cache(None)
def tmono(p):
    a,d,e=p
    return t0**a*(1-t0)**d*(2-t0)**e
def tmerge(L):
    a=tuple(map(min,zip(*(p for p,x in L))))
    return a,sum((tmono(tuple(i-j for i,j in zip(p,a)))*x for p,x in L),C.constant(0))
def tterms(p,M):
    V=defaultdict(lambda:[Q(0)]*NQ)
    for (t,z,b),v in M.terms():
        assert z==0
        if b<NQ:V[t][b]=v
    for t,f in V.items():yield add(p,(t,0,0)),Series(f,prec=NQ)
def polyone(E,X):
    t=time.time()
    W=defaultdict(dict)
    for (p,k,g),x in X.items():
        if not x.length():continue
        a,d,z,c,v,w=p
        for b,v0 in enumerate(x.coeffs()):
            if v0:W[k,g,d,z,c,v,w][a,b]=v0
    J=defaultdict(list)
    for (k,g,d,z,c,v,w),D in W.items():
        a=min(i for i,b in D)
        M=C.from_dict({(i-a,0,b):x for (i,b),x in D.items()})
        for key,p,U in splitpoly(z,c,v,w):J[key,k,g].append((add(p,(a+v+w,d,0)),M*U))
    work=defaultdict(dict)
    for (key,k,g),L in J.items():
        for p,v in tterms(*tmerge(L)):work[key][p,k,g]=v
    print('poly div',sum(map(len,work.values())),time.time()-t,flush=True)
    stage=1
    verbose=True
    out={}
    d=E.M[stage][0].nrows()
    while work:
        i,n=max(work,key=lambda q:abs(q[1]+1))
        T=work.pop((i,n))
        if n==-1:
            for (p,k,G),x in T.items():
                if x.length():addterm(out,(p,k+i*d,G),x)
            continue
        # One IBP step. Solve (n+1+bR) in a truncated series.
        coeff=E.coeff(stage,i,n)
        pair={}
        for (p,k,G),x in T.items():
            if not x.length():continue
            for l,j,c in coeff[k]:
                addterm(pair,(p,l,j,G),x*c)
        for (p,l,k,G),x in pair.items():
            if not x.length():continue
            V=[0]*len(E.M[stage]);V[i]=n+1;V[l]=-1
            for (h,m,r),g in divide(stage,tuple(V)).items():
                if h==i and m==n:continue
                assert abs(m+1)<abs(n+1)
                addterm(work[h,m],(add(p,r),k,G),x*g)
    if stage==1:out=compress(out,2)
    if verbose:print('out',stage,summary(out),round(time.time()-t,2),flush=True)
    return out


def calc(c,E,j,op):
    t=time.time()
    tag=word(c,E)
    D=initial(pentagons(c,E,j),13 in E)
    T=spread(D,j)
    print('pent',tag,j,summary(T),time.time()-t,flush=True)
    if not T:return {}
    Y=polyzero(op,T)
    if j==2 or (j==1 and tag.endswith('q')):
        assert all(k//4 != 3-j for p,k,G in Y)
    H=polyone(op,Y)
    return grouped(2,op,H)
def compare(D,tag,j):
    V=readstash(tag,j)
    W={(k,g):v for (p,k,g),v in D.items()if v.length()}
    assert not V.keys()^W.keys(),(tag,j,len(V),len(W))
    assert all(not (v-W[key]).length() for key,v in V.items())
    print('exact match',tag,j,len(V),flush=True)
if __name__=='__main__':
    op=PolyBox(0,0)
    for E in [(3,3,7),(3,6,7)]:
        tag=word('FAA',E)
        D=calc('FAA',E,0,op)
        compare(D,tag,0)

