"""A genuine m=2 collision. Full b^0 log(z)/z from one simultaneous face."""
from v20a3 import *
from v20rmv import simultaneous
import sympy as s
from itertools import islice
def colliding():
    # Test for a root repeated within the chosen pulling triangulation,
    # not merely incidence on a non-simplicial cone.
    from v20mfan import base
    hit=[]
    for g,m,i,j in simultaneous():
        e,M,V=directions('RV')[g];A=Pull(np.array(V),base('RV',e,M))
        mask=(1<<i)|(1<<j)
        @lru_cache(None)
        def occurs(Z,n,needed):
            if Z&needed!=needed:return False
            if Z.bit_count()==n:return True
            p=Z&-Z
            if p==needed:return True
            return any(occurs(z,n-1,needed&~p)for z in A.mesh(Z,n))
        if any(occurs(Z,A.n,mask)for Z in A.maximal):
            k,K=next((k,K)for k,K in enumerate(A.cones())if i in K and j in K)
            hit.append((g,i,j,k,K))
        occurs.cache_clear();A.mesh.cache_clear();A.size.cache_clear()
    return hit
def face():
    f,V=mfamily('RV',102)
    K=next(islice(Pull(V,f.P).cones(),166,None))
    assert K==(0,3,7,9,10,15,17,18)
    c,w=geom(f,V[list(K)])
    row=next(islice(f.expanded(),2044,None))
    B=c.block(row)
    assert w==(0,2,0,0,0,0,1,2) and B.a==(10,4,4,4,1,1,1,4)
    assert B.factor[0]==-384 and B.power==(1,3,-1,4,3)and B.color==3
    assert B.slope==(14,6,10,2,0,0,2,6)
    X=s.symbols('u0:8')
    def poly(P):return s.expand(sum(s.Rational(str(v))*prod(x**i for x,i in zip(X,r))for r,v in P.items()if not r[1]and not r[7]))
    assert all(poly(P)==1 for P in B.numer+B.P[:3])
    assert poly(B.P[3])==s.expand(1+(X[4]+X[5]+X[0]**2*(1+X[2]**2))**2)
    assert poly(B.P[4])==1+X[3]**2
    return list(map(str,B.factor.coeffs()))
def answer():
    # a=u(1+v), w=t4+t5. Convolve two polynomial pieces W(a) and L(w).
    x,a,r=s.symbols('x a r')
    W=s.integrate(r**2*(a-r),r)
    q=[W.subs(r,l)-W.subs(r,a/2)for l in (a,1)]
    pieces=[0]*4
    for i,g in enumerate(q):
        for j,h in enumerate([x-a,2-x+a]):
            F=s.integrate(s.expand(g*h),a)
            for t,(lo,hi) in enumerate([(i,x-j),(x-j-1,i+1)]):
                pieces[i+j+t]+=s.expand(F.subs(a,hi)-F.subs(a,lo))
    u=s.S.Zero
    for j,p in enumerate(pieces):
        F=s.integrate(p/(1+x*x)**4,x,risch=True)
        if F.has(s.Integral):F=s.integrate(p/(1+x*x)**4,x)
        assert s.cancel(F.diff(x)-p/(1+x*x)**4)==0
        u+=F.subs(x,j+1)-F.subs(x,j)
    exact=s.expand(-u/8)
    return exact,pieces
def independent(n):
    # Direct product Gauss integral over the four uncontracted coordinates.
    from scipy.special import roots_legendre
    t,w=roots_legendre(n);t=(1+t)/2;w=w/2
    a=t[:,None]+t[None,:]
    u=t[:,None]**2*(1+t[None,:]**2)
    A=w[:,None]*w[None,:]
    B=A*t[:,None]**9*t[None,:]**3
    return -.5*sum(y*np.sum(A/(1+(x+a)**2)**4)for x,y in zip(u.flat,B.flat))
if __name__=='__main__':
    hit=colliding()
    assert [r[0]for r in hit]==[18,101,102,399]
    f=face()
    y,pieces=answer()
    cross=independent(26)
    print(hit,f,y,s.N(y,28),cross,flush=True)
    assert abs(float(y)-cross)<2.e-16
    row=dict(scope='One RV FFf source term only, coefficient of b^0 log(z)/z; not a full family.',
       pairwise_simplicial=hit,group=102,sector=166,source=2044,factor=f,polynomials=list(map(str,pieces)),
       closed=str(y),value=str(s.N(y,38)),independent_gauss=cross,difference=abs(float(y)-cross))
    (results/'v20rmv_double.json').write_text(json.dumps(row,indent=1)+'\n',encoding='utf8')
