"""CDR labelled identical-exchange q qbar q qbar g interference.
Use dPi5, tr(1)=4 and divide by a four-dimensional Born trace of 4.
All original inverse propagators are replaced by the same G_J. External
polarizations are contracted with -g even at finite J. All leg indices zero-based.
"""
from itertools import combinations,product
from functools import lru_cache
from collections import Counter,defaultdict
from math import prod
from phase_mom3 import ctx,F,ROOT
from idt5 import X,ORIENT
R=ctx(5)
ZERO=R.constant(0)
ONE=R.constant(1)
G=R.gens()
EDGES=tuple(combinations(range(5),2))
BASIS=tuple(tuple(int(i==j) for j in range(5)) for i in range(5))
H=-1
V=-2
def vec(*pairs):
    return tuple(sum(c*p[i] for c,p in pairs) for i in range(5))
def add(*terms):return tuple(map(sum,zip(*terms)))
def mask(p):
    assert set(p)<={0,1} and 2<=sum(p)<=4
    return sum(a<<i for i,a in enumerate(p))
def graphs(order,link):
    """Primary word, secondary word, three inverse propagators,
    (P,S,2W), and possible external polarization contraction with a momentum.
    """
    p,q,a,b,k=(BASIS[i] for i in order)
    K=add(a,b);L=add(K,k)
    Q1=add(p,L);Q2=add(q,L)
    def term(A,B,den,w,sign=1,extra=None):
        return tuple(A),tuple(B),tuple(sorted(map(mask,den))),tuple(j*sign for j in w),extra
    # P_L and P_R, including the sign of each oriented slash propagator.
    for u,r,t,l,h in [(V,k,link,K,1),(link,K,V,k,-1)]:
        z=add(p,r);y=add(q,l)
        w=(1,0,h)
        yield term((u,z,t,Q1,H),(link,),(K,z,Q1),w)
        yield term((u,z,H,y,t),(link,),(K,z,y),w,-1)
        yield term((H,Q2,u,y,t),(link,),(K,Q2,y),w)
    # J(U) contracted with S_L, S_R or one of the three terms of the triple vertex.
    for h,Q in [(1,Q1),(-1,Q2)]:
        def J(U):return (U,Q,H) if h==1 else (H,Q,U)
        z=add(a,k);y=add(b,k)
        yield term(J(link),(V,z,link),(L,Q,z),(0,1,-1),h)
        yield term(J(link),(link,y,V),(L,Q,y),(0,1,1),-h)
        w=(0,0,2)
        yield term(J(link),(link,),(K,L,Q),w,h,vec((-1,L),(-1,K)))
        yield term(J(vec((1,K),(-1,k))),(V,),(K,L,Q),w,h)
        yield term(J(V),(add(k,L),),(K,L,Q),w,h)
@lru_cache(None)
def reductions(word):
    """Eliminate repeated Lorentz labels before performing slash trace."""
    repeated=[i for i,x in enumerate(word) if x<0]
    if not repeated:
        assert len(word)==8
        return {(0,word):1}
    n=len(word)
    j,i=min(((word.index(word[i],i+1) if word[i] in word[i+1:] else n+word.index(word[i]))-i,i) for i in repeated)
    a=word[i:]+word[:i]
    assert a[0]==a[j]
    u,v=a[1:j],a[j+1:]
    r=Counter()
    for (deg,w),c in reductions(u+v).items():r[deg+1,w]+=(-1)**len(u)*c
    for l,x in enumerate(u):
        t=u[:l]+u[l+1:]+(x,)+v
        for key,c in reductions(t).items():r[key]+=2*(-1)**l*c
    return {k:v for k,v in r.items() if v}
@lru_cache(None)
def wick(word):
    if not word:return [((),1)]
    return [(tuple(sorted((tuple(sorted((word[0],q))),)+pairs)),(-1)**(j-1)*sign)
             for j,q in enumerate(word[1:],1) for pairs,sign in wick(word[1:j]+word[j+1:])]
@lru_cache(None)
def pattern(coeff):
    tab=Counter()
    for (degree,w),n in reductions(coeff).items():
        for pairs,s in wick(w):tab[degree,pairs]+=n*s
    return [(a,b,k) for (a,b),k in tab.items() if k]
@lru_cache(None)
def twice(x,y):
    return sum((s*(x[i]*y[j]+x[j]*y[i]) for s,(i,j) in zip(G,EDGES)),ZERO)
def trace(left,right):
    A,B,_,_,u=left
    C,E,_,_,v=right
    q=(BASIS[0],)+A+(BASIS[1],)+E[::-1]+(BASIS[2],)+B+(BASIS[3],)+C[::-1]
    if u is not None or v is not None:
        assert q.count(V)==1
        q=tuple((u or v) if x==V else x for x in q)
    momenta=[];abstract=[]
    for x in q:
        if type(x)==tuple:
            abstract.append(len(momenta));momenta.append(x)
        else:abstract.append(x)
    assert len(momenta)==8
    dots={(i,j):twice(momenta[i],momenta[j]) for i,j in combinations(range(8),2)}
    t=defaultdict(lambda:ZERO)
    for degree,pairs,f in pattern(tuple(abstract)):
        if any(not dots[pair] for pair in pairs):continue
        t[degree]=t[degree]+prod(dots[pair] for pair in pairs)*f
    return t
@lru_cache(None)
def data():
    # Spin sum tr(1)=4 omitted; products of four twice-dots retained.
    # K=(P+S)(P'+S'); U=2(J-K)=2W(P'-S')+(P-S)2W'.
    out=defaultdict(lambda:[ZERO,ZERO])
    for l,r in product(graphs(ORIENT[0],-3),graphs(X,-4)):
        p,s,w=l[3];q,t,h=r[3]
        K=(p+s)*(q+t)
        U=w*(q-t)+(p-s)*h
        if not K and not U:continue
        den=tuple(sorted(l[2]+r[2]))
        for n,z in trace(l,r).items():
            entry=out[den,n]
            entry[0]=entry[0]+z*K
            entry[1]=entry[1]+z*U
    reductions.cache_clear();wick.cache_clear();pattern.cache_clear()
    return {key:tuple(value) for key,value in out.items() if any(value)}
def geom(s,J):
    a=ONE
    for _ in range(1,J):a=ONE+(ONE-s)*a
    return a
@lru_cache(None)
def inverse(k,J):
    s=sum((p for (i,j),p in zip(EDGES,G) if (k>>i)&1 and (k>>j)&1),ZERO)
    return geom(s,J)
def relabel(p,order):
    labels={e:x for e,x in zip(EDGES,G)}
    return p.compose(*(labels[tuple(sorted((order[i],order[j])))] for i,j in EDGES))
def coeffs(K,U):
    return (-K/64,(4*K-U)/256,(U-2*K)/512)
def average(p):
    return sum((relabel(p,o) for o in ORIENT),ZERO)/4
def poly(D,J=1):
    """Tuple (FFF,FFA,FAA), covariance -g, dPi5, fixed Born 4. D integer or fmpq."""
    if type(J)!=int or J<1:raise ValueError('positive integer J required')
    D=F(D)
    K=ZERO;U=ZERO
    for (den,k),(a,b) in data().items():
        f=D**k
        if J>1:f=prod(inverse(m,J) for m in den)*f
        K=K+a*f;U=U+b*f
    return coeffs(average(K),average(U))

def eps_coeffs(J=1):
    """Rows k=0..4 of the exact expansion in eps=(4-D)/2, Born factor not converted."""
    from math import comb
    if type(J)!=int or J<1:raise ValueError('positive integer J required')
    K=[ZERO]*5;U=[ZERO]*5
    for (den,k),(a,b) in data().items():
        if J>1:
            w=prod(inverse(m,J) for m in den)
            a,b=a*w,b*w
        K[k]=K[k]+a;U[k]=U[k]+b
    rows=[coeffs(average(a),average(b)) for a,b in zip(K,U)]
    return tuple(tuple(sum((rows[k][col]*(comb(k,i)*(-2)**i*4**(k-i))
                for k in range(i,5)),ZERO) for col in range(3)) for i in range(5))

if __name__=='__main__':
    import time
    start=time.time()
    print('tables',len(data()),'seconds',time.time()-start)
    for d,j in [(4,1),(F(15,4),1),(4,2)]:
        y=poly(d,j)
        print(d,j,[len(x) for x in y], [x.total_degree() for x in y],time.time()-start)
