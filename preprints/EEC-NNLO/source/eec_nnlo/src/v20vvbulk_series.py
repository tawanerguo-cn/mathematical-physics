"""Rational Bernstein summands for all 69,984 minimal joint cones.

This is the exact reference implementation, not the fast C++ truncation.
The rational parameter t0 defines z=(2*t0/(1+t0**2))**2. No endpoint contacts.
"""
from v20vvbulk_atlas import *

def plans(k,raw):
    """Raw is readatlas(k). Bound every descended numerator before shifting."""
    K=chain(k);N=len(K);where={}
    for rev in (False,True):
        s={(*p,*E,m)for (k0,c,r,p,E,m)in raw if r==rev and k0==k}
        if s:where[rev]=np.array(sorted(s),np.int16)
    @cache
    def lower_at(key):
        h=np.array(key[:10]);a=np.array(key[10:-1]);f=key[-1]
        best=100000
        for inv,mir in assignments(K,k):
            p=rawperm(inv)
            y=h[list(mapperm(p))]
            for rev,rows in where.items():
                M=reflect(K)if rev else K
                alpha=a[::-1]if rev!=mir else a
                L=[min([int(q)for q,m in zip(alpha,M)if m>>i&1]or [500])for i in range(4)]
                U=min(L[i]+L[j]+int(v)for (i,j),v in zip(edges,y))
                V=[min(int(y[j])+L[u+v-i]for j,(u,v)in enumerate(edges)if i in (u,v))for i in range(4)]
                vec=np.array([*y,U,*V,f],np.int16)
                best=min(best,int((rows@vec).min()))
        return best
    for desc,R,det,H,A,F,W,V in cones(k,k in paired,tight):
        L=np.array([lower_at(tuple(map(int,(*h,*a,f))))for h,a,f in zip(H.T,A.T,F)])+W-(N-2)*F
        d=np.maximum(0,1-L)
        assert np.all(V[d>0]>0)and int(d.max())<=5 and sum(d>0)<=5
        yield desc,R.tolist(),det,list(map(int,d)),list(map(int,V))
def phase(t0,desc,U,V,r,beta):
    """Return ten s-masses, pi times the angular density and Delta."""
    sec,chart,rev,ori,t=desc
    z=(2*t0/(1+t0*t0))**2
    q=(1-t0*t0)/(1+t0*t0)
    eta=(1+t0)/2
    X,Y,J=U,V,Q(1)
    if sec<4:
        if chart==0:X/=2
        else:X=1-U/2;J=U/(2*X)
        ang=t0*X;slope=eta-t0 if sec&2 else -t0
        dr=X*slope*Y*(beta if sec&1 else 1)
        R=ang+dr;s=Y*(1 if sec&1 else beta)
        jac=t0*X*abs(slope)*Y
    elif sec==4:
        if chart==0:X/=2
        elif chart==1:X=1-U/2;Y/=2;J=U/(2*X)
        else:
            X,Y=1-U/2,1-U*V/2;J=U**2*V/(4*X*Y)
            if chart==3:X,Y=Y,X
        ang=t0*X*Y;R=eta*X;dr=R-ang;s=beta;jac=t0*eta*X
    else:
        if chart==0:Y/=2
        else:Y=1-V/2;J=V/(2*Y)
        ang=t0*Y;R=eta+(1-eta)*X;dr=R-ang;s=beta;jac=t0*(1-eta)
    m=4*(1-z)/z*(ang/(1-ang**2))**2
    H=1-m;d=q*(1+ang**2)/(1-ang**2)
    ymax=H/(1+d);y=ymax*r;D=1-z*y;A=H-y;x=A/D;B=y*d**2/D
    den=(1+R**2)*(1+ang**2);az=4*R*ang*s**2/(1+s**2)
    u=(dr**2+az)/den;v=((R+ang)**2-az)/den
    if rev:u,v=v,u
    E=[z*x*y,A*u,A*(1-u),B*v,B*(1-v),m]
    assert sum(E)==1 and min(E)>0
    h=[sum(E[i]for i in mass(k))for k in masks]
    w=4*(x*y)**2*ymax/(2*D)*2*m*(1+ang**2)/(ang*(1-ang**2))*jac
    w*=2*R/(1+R**2)**2*2/(1+s**2)*X*Y*J*r
    delta=4*z*(1-z)*m*(x*y*R/(1+R**2)*2*s/(1+s**2))**2
    return h,w,delta
@cache
def card(n,i,d,a,depth):
    """b^[d>0] times the exact Mellin moment of B_{i,n} through b^depth."""
    B=Poly([0,1]);u=B if d else Poly([1])
    v=Poly([1])
    for j in range(i+1,n+2):v*=j-d+a*B
    u*=comb(n,i)*factorial(n-i)
    if not v[0]:
        assert d and a
        u,v=u.right_shift(1),v.right_shift(1)
    ret=[]
    for j in range(depth+1):
        ret.append((u[j]-sum(ret[r]*v[j-r]for r in range(j)))/v[0])
    return Poly(ret)
def term(k,raw,plan,t0,n,index):
    """One exactly rational times exponential/Gamma summand. index entries in [0,n]."""
    desc,R,det,d,V=plan
    ispair=k in paired
    d=[*d,0];V=[*V,0 if desc[0]in (1,3)else 2]
    d0=1+int(ispair)+sum(j>0 for j in d)
    assert len(index)==len(d)and all(0<=i<=n for i in index)
    nodes=[Q(i+1,n+2)for i in index]
    # A high-order flat upper endpoint removes R log^k R corner derivatives.
    L=(3+sum(d))if desc[0]in (0,1) else 1
    tau=[1-(1-u)**L for u in nodes]
    jac=prod(L*(1-u)**(L-1)for u in nodes)
    u=[prod(x**j for x,j in zip(tau,col))for col in zip(*R)]
    h,w,delta=phase(Q(t0),desc,*u[:3],tau[-1])
    t=desc[-1];a=[Q(0)]*len(t)
    if ispair:
        for j,(x,y)in enumerate((t[:2],t[2:])):
            a[x]=1/(1+u[3+j]);a[y]=1-a[x]
    else:
        y=[Q(1),*u[3:]]
        for j,v in zip(t,y):a[j]=v/sum(y)
    o=images(k)[desc[-2]]
    F,polys=integrand(k,raw,[h[i]for i in o],a,stop=d0)
    regular=det*w*prod(a)*jac*prod(x**m for x,m in zip(nodes,d))/prod(tau[:-1])
    delta*=F/prod(x**j for x,j in zip(nodes,V))
    weights=prod(card(n,i,m,v,d0)for i,m,v in zip(index,d,V))
    return dict(shift=-d0,paired=ispair,arg=delta,
                P={c:Poly([(p*weights)[i]*regular for i in range(d0+1)])for c,p in polys.items()})
def analytically_sum(k,t0,n,limit=None):
    """Iterate a complete level lazily; count limit only for tests of individual charts."""
    raw=readatlas(k);count=0
    for plan in plans(k,raw):
        for index in product(range(n+1),repeat=len(plan[-1])+1):
            if limit is not None and count>=limit:return
            yield term(k,raw,plan,t0,n,index)
            count+=1

def coefficients(item,dps=50):
    """Laurent coefficients of one summand, from its stated shift through 0."""
    from mpmath import mp
    with mp.workdps(dps):
        def q(x):return mp.mpf(int(x.p))/int(x.q)
        depth=-item['shift'];p=int(item['paired'])
        ell=[0,mp.log(q(item['arg']))-1]
        for j in range(2,depth+1):
            c=1+2*p*(-1)**j-(1+p)*(-2)**j
            if not j%2:c-=2*(2**j-1)
            ell.append(((-1)**j+c*mp.zeta(j))/j)
        g=[1/mp.pi]
        for j in range(1,depth+1):
            g.append(mp.fsum(i*ell[i]*g[j-i]for i in range(1,j+1))/j)
        return {c:[mp.fsum(q(v[i])*g[j-i]for i in range(j+1))for j in range(depth+1)]
                for c,v in item['P'].items()}
