"""One reflected exponent per composite factor. Avoid per-monomial Python matrices."""
import v20rmv_pinch as p
from math import prod
from time import monotonic
def decode(lo,i,a):
    nu=lo[8:8+i]+lo[9+i:]
    return lo[:8]+nu+(2*a-4-sum(nu),-a)
def compact(N,E,i,D,piv,show=True):
    K=7
    W=p.Pack(p.mask(N,i),E,piv,K)
    C=W.C;G=C.gens()
    one=C.constant(1);t0=monotonic()
    def ex(j):
        m=tuple(int(j==k)for k in range(13))
        return W.conv(decode(m,i,2)[:-1]+(0,))
    exps=[ex(j)for j in range(13)]
    sign=[min(v) < 0 for v in zip(*exps)]
    assert all(not(min(v)<0<max(v))for v in zip(*exps))
    assert all(k in W.rules for k,sg in enumerate(sign)if sg)
    arg=[prod((g**abs(t)for g,t in zip(G,h)if t),start=one)for h in exps]+[W.B]
    inv=sorted((j for j,t in enumerate(sign)if t),key=lambda j:len(W.X.keys[j]))
    pieces=[]
    for (j,a),(lo,V)in sorted(D.items()):
        if j!=i or not V:continue
        # V is a polynomial in x,y,m,t,c,P,1-x,1-y, five alphas and b.
        assert not V.degrees()[8+i] and not lo[8+i]
        e=list(W.conv(decode(lo,i,a),True))
        q=V.compose(*arg,ctx=C)
        sizes=[len(V),len(q)]
        for k in inv:
            if not q or q.degrees()[k]==0:continue
            z=C.constant(0);r=-1
            while q:
                q,h=divmod(q,G[k])
                z=z*W.rules[k]+h
                r+=1
            q=z;e[k]-=r
            while q and e[k]<0:
                z,h=divmod(q,W.rules[k])
                if h:break
                q=z;e[k]+=1
            sizes.append(len(q))
        if not q:continue
        f=p.poch(a,-1)*p.b/p.R(p.Poly([2,3,1]))
        T=p.Series(f.u.coeffs(),prec=K+1)/p.Series(f.v.coeffs(),prec=K+1)
        mult=sum((G[-1]**k*w for k,w in enumerate(T.coeffs())if w),start=C.constant(0))
        q=(q*mult)%(W.B**(K+1))
        if q:pieces.append((tuple(e),q))
        if show:p.status('project',i,a,sizes,len(q),round(monotonic()-t0,2))
    if not pieces:return W.D,{}
    e,q=W.normalize(pieces);del pieces
    # Across different Gamma orders keep H,F as independent composite letters.
    for k in inv:
        if len(W.X.keys[k])>2 or not q.degrees()[k]:continue
        arg=list(G);arg[k]=W.rules[k]
        q=q.compose(*arg)
    Z=p.defaultdict(lambda:p.Mat(K+1,1))
    for h,w in q.terms():Z[p.plus(e,tuple(map(int,h[:-1])))][int(h[-1]),0]=w
    if show:p.status('packed',i,len(q),len(Z),round(monotonic()-t0,2))
    return W.D,dict(Z)

