"""Analytic acceleration and Laurent tail bounds for v20horn.
Every total-degree coefficient is closed over Q before transformation.
"""
from v20horn import *
def map_point(B):
    t=arb(1-B.rho).sqrt()
    return (1-t)/(1+t)
def accelerated_majorant(B,R,r=None):
    """C(r,R) for simultaneous circles in b and v. R is a rational number."""
    if not isinstance(R,Q):R=Q(str(Fraction(str(R))))
    C,H,A,r,rho=majorant(B,r)
    if not rho:return C
    assert 0<R<1
    W=4*R/(rho*(1-R)**2)
    L=((1-R)/(1+R))**2
    d=max(1,max(max(map(sum,P))for P in B.P))
    delta=min(Q(1,d),L/(4*d*W))
    dn=sum(max(map(sum,p)) for p in B.numer)
    C*=arb(delta*dn).exp()
    C*=arb(2/(1-R)**4)**H
    C*=arb(1+(1+(1+delta)*A/delta)/r)**A
    return C
def accelerated_tail(B,N,j=0,R=None):
    if not B.rho or j < -B.poles:return arb(0)
    x=map_point(B)
    w=majorant(B);r=w[3]
    if R is None:
        k=4*w[1]+4*w[2]+2
        R=max(Q(1,2),Q(N+1,N+1+k))
    if not x<arb(R):return arb('+inf')
    return accelerated_majorant(B,R)*arb(r)**(-j)*(x/arb(R))**(N+1)/(1-x/arb(R))
def target_degree(B,goal,j,accelerated=True):
    """Find a sufficient total degree for absolute tail < goal."""
    if j < -B.poles or not B.rho:return 0
    bound=accelerated_tail if accelerated else tail
    goal=arb(goal)
    if not goal>0:raise ValueError('positive absolute error required')
    high=1
    while not bound(B,high,j)<goal:high*=2
    low=-1
    while high>low+1:
        m=(high+low)//2
        if bound(B,m,j)<goal:high=m
        else:low=m
    return high

def jets(B,N,top=0):
    """Homogeneous layers: D(u)dF/du=(C0(u)+b C1(u))F.
    b^p times integrals over the unit cube before scale(B).
    Integer differences in a layer are summed exactly.
    """
    p=B.poles;cap=p+top+1
    if cap<=0:return
    assert cap<=ctx.cap
    ring=fmpq_mpoly_ctx.get(tuple('q'+str(i)for i in range(B.dim)))
    O=ring.constant(1);Z=ring.constant(0)
    C0=[];C1=[];D=[O]
    for j,X in atoms(B,False):
        H=ring.from_dict({r:v for (r,m),v in X.items()})
        def put(T,u):
            T=[*T,Z]
            return [a+H*(u*w-v) for a,w,v in zip(T,D,[Z,*T])]
        C0=put(C0,B.power[j])
        C1=put(C1,B.rate[j])
        D=[a-H*v for a,v in zip([*D,Z],[Z,*D])]
    length=len(C0)
    one=fmpq_series([1],prec=cap)
    b=fmpq_series([0,1],prec=cap)
    @lru_cache(None)
    def kernel(i,k):
        a=B.a[i]+k;s=B.slope[i]
        if not a:
            assert s and B.a[i]<=0
            return one/s
        return (b if B.a[i]<=0 else one)/(a+s*b)
    W=prod((ring.from_dict(R)for R in B.numer),start=O)
    mass=prod(m**(-p)for m,p in zip(B.mass,B.power))
    start=[W*(B.factor[k]*mass)for k in range(cap)]
    history=[]
    for n in range(N+1):
        if n==0:F=start
        else:
            F=[Z]*cap
            for l in range(1,min(n,length)+1):
                Y=history[-l]
                A=C0[l-1]-D[l]*(n-l)
                F=[a+A*y+C1[l-1]*z for a,y,z in zip(F,Y,[Z,*Y])]
            F=[v*Q(1,n)for v in F]
        history.append(F)
        if len(history)>length:history.pop(0)
        def integrate(poly):
            t=fmpq_series([],prec=cap)
            for r,c in poly.terms():
                t+=c*prod(kernel(i,int(k))for i,k in enumerate(r))
            return t
        r=sum((integrate(T)*b**i for i,T in enumerate(F) if T),fmpq_series([],prec=cap))
        yield r

def mapped(layers,rho,cap):
    """Exact coefficients in the conformal variable v."""
    yield layers[0]
    if not rho:return
    steps=[(4/rho)**i *layers[i]for i in range(len(layers))]
    for j in range(1,len(layers)):
        t=fmpq_series([],prec=cap)
        for k in range(1,j+1):
            t+=steps[k]*((-1)**(j-k)*comb(j+k-1,j-k))
        yield t
def values(B,N,top=0,accelerated=True,enclose_tail=False):
    p=B.poles;cap=p+top+1
    if cap<=0:return {}
    L=list(jets(B,N if B.rho else 0,top))
    if accelerated and B.rho:
        L=list(mapped(L,B.rho,cap));v=map_point(B)
    else:v=arb(1)
    weights=[arb(0)]*cap
    for q in reversed(L):
        weights=[c*v+arb(q[j])for j,c in enumerate(weights)]
    x=arb_series(weights,prec=cap)*scale(B,cap)
    A={k-p:x[k]for k in range(cap)}
    if not enclose_tail:return A
    bound=accelerated_tail if accelerated else tail
    return {j:a+arb(0,bound(B,N,j))for j,a in A.items()}
