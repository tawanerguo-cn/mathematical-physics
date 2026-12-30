"""Short-edge (0, 1 or 2) Gauss-Manin transport after the RR detector matching.
All arithmetic is exact over Q at a rational spectator, source and b point. Degenerate
coincident lines are taken by continuity in the formulas; see v20rhardgen.md.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen import *
from sympy.polys.fields import field
from sympy.polys.domains import QQ
from flint import fmpq_poly as Poly,fmpq_series as Series,ctx
K,x=field('x',QQ)
one=K.one;zero=K.zero
def matmul(M,N):
    return [[sum((v*w for v,w in zip(row,col)),zero)for col in zip(*N)]for row in M]
def inverse(M):
    assert len(M)==3
    def cof(i,j):
        a,b=(r for r in range(3)if r!=i);c,d=(r for r in range(3)if r!=j)
        return (-1)**(i+j)*(M[a][c]*M[b][d]-M[b][c]*M[a][d])
    co=[[cof(i,j)for i in range(3)]for j in range(3)]
    det=sum(co[i][0]*M[0][i] for i in range(3))
    if not det:raise ArithmeticError('dependent lines, take a generic source and pass to its limit')
    return [[v/det for v in row]for row in co]
def transport(Y,nu,powers):
    H=[[one,-one,-one]]+[[one,-a,-b]for a,b in Y]
    A=inverse(H);c=A[0]
    if not all(c):raise ArithmeticError('zero barycentric coefficient, take a generic source')
    h=[-a.diff(x)/a for a in c]
    V=matmul(A,[[d*u-u.diff(x)for u in row]for d,row in zip(h,H)])
    assert not any(V[0])
    theta=h[0]*nu-h[1]*powers[0]-h[2]*powers[1]+V[1][1]+V[2][2]
    return theta,V[1:]
def polyval(p,t):
    h=zero
    for a in p[::-1]:h=h*t+a
    return h
def rational_split(num,roots,powers,nu):
    """Integral of (1-u)^nu P(u) prod(1-z_i u)^-r_i. Return constant and J_h."""
    den=Counter()
    for z,m in zip(roots,powers):
        if z:den[z]+=m
    out=defaultdict(lambda:zero);p=list(num)
    while p and not p[-1]:p.pop()
    for z,m in den.items():
        # y=1-z*t, coefficient of y^j at this root.
        a=[sum((p[h]*comb(h,j)*(-1)**j/z**h for h in range(j,len(p))),zero)for j in range(m)]
        for w,r in den.items():
            if z==w:continue
            b=[(-1)**j*comb(r+j-1,j)*(w/z)**j/(one-w/z)**(r+j)for j in range(m)]
            a=[sum((a[h]*b[j-h]for h in range(j+1)),zero)for j in range(m)]
        for j,q in enumerate(a):
            if q:out[z,m-j]+=q
    # Divide successively by each linear factor to obtain the polynomial part.
    for z,m in den.items():
        for _ in range(m):
            q=[zero]*max(0,len(p)-1)
            for h in reversed(range(len(q))):
                q[h]=((q[h+1]if h+1<len(q)else zero)-p[h+1])/z
            p=q
    coeff=Q(1)/(nu+1)
    for j,a in enumerate(p):
        out[None]+=a*coeff
        coeff*=Q(j+1)/(nu+j+2)
    return {k:v for k,v in out.items()if v}
def aspoly(p):
    if not p:return Poly([])
    return Poly([p.get((i,),0)for i in range(p.degree()+1)])
def rc(p):
    """Convert exact rational x function to regular numerator and denominator with a shift."""
    if not p:return 0,Poly([]),Poly([1])
    a,b=aspoly(p.numer),aspoly(p.denom)
    def val(t):return next(i for i,v in enumerate(t.coeffs())if v)
    i,j=val(a),val(b)
    return i-j,Poly(a.coeffs()[i:]),Poly(b.coeffs()[j:])
def coeff(p,n):
    """Regular Taylor expansion, to x^n inclusive."""
    i,a,b=rc(p)
    if i<0:raise ArithmeticError(('unexpected negative power',i,p))
    if not a or i>n:return Poly([])
    z=Series(a,prec=n-i+1)/Series(b,prec=n-i+1)
    return Poly([0]*i+z.coeffs())
def linear(terms,jfun,n):
    """Sum rational multiples of regular periods. General Laurent cancellations are retained."""
    if not terms:return Poly([])
    h={k:rc(v)for k,v in terms.items()if v}
    m=max([0]+[-i for i,a,b in h.values()])
    val=Poly([])
    for k,(i,a,b)in h.items():
        if i>n:continue
        dig=n-i+1
        f=Poly([1])if k is None else jfun(k,dig-1)
        s=Series(a,prec=dig)*Series(f,prec=dig)/Series(b,prec=dig)
        val+=Poly([0]*(i+m)+s.coeffs())
    if any(val[j]for j in range(m)):raise ArithmeticError(('nonregular linear combination',m,val))
    return Poly(val.coeffs()[m:n+m+1])
def ode(A,B,n):
    """Solve x*y'=A(x)y+B(x), A rational analytic, B a truncated series."""
    i,P,H=rc(A)
    if i<0:raise ArithmeticError(('irregular singularity',i))
    if i:P=Poly([0]*i+P.coeffs())
    R=B*H
    y=[]
    l=max(len(H),len(P))
    for j in range(n+1):
        den=j*H[0]-P[0]
        if not den:raise ArithmeticError(('resonance: use generic b',j))
        y.append((R[j]+sum((P[k]-(j-k)*H[k])*y[j-k]for k in range(1,min(l,j+1))))/den)
    return Poly(y)
def unitjet(Z,L,R,lam,n,info=None):
    """F_{L,R;lam}(Z(x)) through x^n. Z is a matrix over K vanishing at x=0."""
    ctx.cap=max(ctx.cap,n+36)
    if not L or not R:return Poly([1])
    nu=lam-sum(L)-1
    fast={};count=Counter()
    def J(key,N):
        z,h=key
        if key not in fast or fast[key][0]<N:
            scale=x*z.diff(x)/(z*(one-z))
            fast[key]=(N,ode(scale*(h*z-nu-1),coeff(scale,N),N))
            count['one']+=1
        return fast[key][1]
    if len(L)==1:
        m=L[0]
        S=rational_split([zero]*(m-1)+[one],Z[0],R,nu)
        res=linear(S,J,n)*prod(lam-j for j in range(1,m+1))/factorial(m-1)
    else:
        assert L==(1,1)and len(R)in (2,3)
        def G(Y,N):
            U,V,powers=Y
            mat=(U,V)
            theta,vec=transport(mat,nu,powers)
            S=defaultdict(lambda:zero)
            for i,(a,b,c)in enumerate(vec):
                face=[a,c if i==0 else b];z=[u[1-i]for u in mat]
                for key,v in rational_split(face,z,powers,nu).items():S[key]+=x*v
            B=linear(S,J,N)
            count['two']+=1
            return ode(x*theta,B,N)
        Y=list(zip(*Z))
        if len(R)==2:res=G((*Y,R),n)
        else:
            assert R==(1,1,1)
            w=inverse([[one,-a,-b]for a,b in Y])[0]
            S={(*[u for j,u in enumerate(Y)if j!=i],(1,1)):q for i,q in enumerate(w)if q}
            res=linear(S,G,n)
        res*= (lam-1)*(lam-2)
    assert res[0]==1
    if info is not None:info.update(count)
    return res
def asZ(T):
    D,p,U,V,C=T
    def f(z):return K(z[0])+x*z[1]
    return [[one-f(c)*f(p)/(f(a)*f(b))for c,b in zip(row,V)]for a,row in zip(U,C)]
def jet(T,L,R,lam,n,info=None):
    """Normalized alpha/beta endpoint series, including (p^... P^-l Q^-r), value 1 at x=0."""
    D,p,U,V,C=T
    ctx.cap=max(ctx.cap,n+36)
    F=unitjet(asZ(T),L,R,lam,n,info)
    t=Series([1],prec=n+1)
    for a,s in zip(U+V,(*L,*R)):
        t/=Series([1,a[1]/a[0]],prec=n+1)**s
    q=Q(1);v=[q]
    for h in range(n):
        q*=p[1]/p[0]*(sum(L)+sum(R)-lam-h)/(h+1)
        v.append(q)
    return Poly((t*Series(v,prec=n+1)*Series(F,prec=n+1)).coeffs())
def point(i,term=0,n=12,lam=Q(17,5),show=False):
    g=data()[i];pl=match(g['masks']);kr=list(kernels(pl))[term];L,R=kr['l'],kr['r']
    T=block(pl,kr,*sample(pl));info={}
    a=jet(T,L,R,lam,n,info)
    if show:print(i,term,L,R,n,info,'first',[str(a[h])for h in range(min(3,n+1))],flush=True)
    return a
def angularjet(T,L,R,lam,J,n,info=None):
    """Normalized z coefficients. Strip (1-z)^b z^(b-k), G B(lam,J) and I(0)."""
    D,p,U,V,C=T
    def tilt(v):return (v[0],v[1]-v[0])
    Y=(D,tilt(p),list(map(tilt,U)),list(map(tilt,V)),[list(map(tilt,row))for row in C])
    g=jet(Y,L,R,lam,n,info)
    c=Q(1);a=[]
    for h in range(n+1):
        a.append(c*g[h])
        c*=(lam+h)/(lam+J+h)
    return Poly(a)
if __name__=='__main__':
    import sys
    for i in map(int,sys.argv[1:]or (3,29,612,253,258,401)):point(i,show=True)
