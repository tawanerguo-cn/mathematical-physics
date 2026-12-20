"""Remaining single-soft angular differences in the hard-first atlas."""
from functools import lru_cache
from itertools import combinations
from mpmath import mp
from v20np5fa_ray import Ray,moments
from v20np5fa_hard import charts

@lru_cache(None)
def four_coefficients():
    from v20np5fa_four import numerator
    return [(tuple(map(int,k)),int(a.p),int(a.q))for k,a in numerator().terms()]

def reduced(ray,e):
    """s_ab times the open tree after the ordered soft limits."""
    s=lambda i,j:e[i]*e[j]*ray.d2[(i,j)]
    if len(e)==3:
        a,b,c=s(0,2),s(0,1),s(1,2)
        return 4*a*(2*a*(a+b+c)+b*b+c*c)
    assert len(e)==4
    a,b,c,d,g,f=(s(i,j)for i,j in ((0,3),(0,1),(0,2),(1,3),(2,3),(1,2)))
    vals=(a,b,c,d,g,f)
    reg=mp.fsum((mp.mpf(p)/q)*mp.fprod(v**k for v,k in zip(vals,ks)if k)
                 for ks,p,q in four_coefficients())
    n=reg+2*b*g*(b*g-c*d)**2*mp.fsum(vals)/f
    return 2*a*n/((b+c+f)*(d+g+f))**2

def polyfit(ray,y):
    """Interpolate only the polynomial after all propagator factors were removed."""
    def f(x):
        return ray.jac(x)*reduced(ray,ray.energies(x))*mp.fprod(1+t*x for t in y)
    h=len(y)-1
    x=[mp.cospi((mp.mpf(i)+mp.mpf('.5'))/h)for i in range(h)]
    v=[f(t)for t in x]
    M=mp.matrix([[t**k for k in range(h)]for t in x])
    c=list(mp.lu_solve(M,mp.matrix(v)))
    check=mp.mpf('.157')
    if abs(mp.polyval(c[::-1],check)-f(check))>(1+abs(f(check)))*mp.sqrt(mp.eps):
        raise ValueError('increase working precision for the projected numerator')
    return c

def logarithms(ray):
    N=len(ray.e);m=ray.m;n=ray.n
    unmeasured=[j for j in range(1,N-1)if j not in (m,n)]
    b=2*mp.fsum(mp.log(ray.e[j])for j in unmeasured)-3*mp.log(ray.H)
    p=int(m not in(0,N-1));q=int(n not in(0,N-1))
    b+=2*p*mp.log(ray.V*(ray.A-1))+2*q*mp.log(ray.U*(ray.A-1))
    return b,2*p,-2*p,-2*q

def integrate(ray):
    y=ray.knots()
    poly=polyfit(ray,y)
    def I(kind='unit',a=1):
        return mp.fdot(poly,moments(y,len(poly)-1,kind,a))
    b,d,l,p=logarithms(ray)
    v=I()
    h=b*v
    if d:h+=d*I('log')
    if l:h+=l*I('log1p',1)
    if p:h+=p*I('log1p',ray.A)
    return v,h

def flow(c,bit):
    """Hard direction, genuine xy dependence, and the two angular cap tests."""
    m,n,k,i,j,t,h,_,cut=map(int,c[:9])
    assert bit in (1,2)
    assert int(c[10])&(3-bit)
    if t:
        assert bit==1
        l=(i+(1 if h else -1))%5
        u=(j+(-1 if h else 1))%5
        if t in (3,5):l,u=u,l
        hard=i
        axis=3 if t==1 else 1 if t==2 else 2
        cx=t<4;cy=True
    else:
        a=(i+(1 if h&1 else -1))%5
        b=(j+(1 if h&2 else -1))%5
        hard,l=(i,a)if bit==1 else(j,b)
        u=(2*hard-l)%5
        axis=3 if cut==bit else bit
        cx=(a-j)%5 in (1,4);cy=(b-i)%5 in (1,4)
    return hard,l,u,axis,cx,cy

def hardray(z,c,bit,r,v,theta):
    hard,l,u,axis,cx,cy=flow(c,bit)
    m,n,k=map(int,c[:3])
    p=[mp.zero]*5;q=[mp.zero]*5;e=[mp.zero]*5
    e[k]=p[k]=q[k]=p[m]=q[n]=mp.one
    ids=[m,n,k]
    if r:
        w=mp.sqrt(v)*mp.expj(theta)
        p[hard]=p[l]+w*p[u];q[hard]=q[l]+w*q[u]
        e[hard]=r/(1-r)
        ids.append(hard)
    ids.sort()
    assert ids[0]==0 and ids[-1]==4
    V=mp.fsum(e[i]*abs(p[i])**2 for i in ids)
    U=mp.fsum(e[i]*abs(q[i])**2 for i in ids)
    W=mp.fsum(e[i]*e[j]*abs(p[i]*q[j]-p[j]*q[i])**2 for i,j in combinations(ids,2))
    if W>=z*U*V:return None,mp.zero
    R=Ray(z,ids.index(m),ids.index(n),*[[a[j]for j in ids]for a in (p,q,e)])
    chi=1/mp.fsum(e[i]**2*abs(p[i]*q[i])**2 for i in ids)
    return R,int(c[9])*chi/(2*z*z*(1-z)*R.H**3*(1-r))

def difference(z,c,bit,r,u,theta,method=integrate):
    R,g=hardray(z,c,bit,r,u,theta)
    a,b=method(R)if R is not None else(mp.zero,mp.zero)
    v=g*a
    w=g*b+(2*mp.log(r)*v if c[5]else 0)
    if int(c[10])&bit:
        T,t=hardray(z,c,bit,mp.zero,u,theta)
        x,y=method(T)
        v-=t*x
        w-=t*(y+x*int(c[11 if bit==1 else 12])*mp.log(r))
    rate=int(c[12 if bit==1 else 11])
    assert rate==2
    return v/rate,w/rate

def angular(z,c,bit,r,u,theta,method=integrate,edge='1e-40'):
    # theta is already the remaining azimuth in the hard direction.
    hard,l,w,axis,cx,cy=flow(c,bit)
    ax,ay=map(int,c[13:])
    b,h=difference(z,c,bit,r,u,theta,method)
    b0,h0=difference(z,c,bit,r,mp.mpf(edge),theta,method)
    q=mp.log(u)
    H=mp.log1p(u)-mp.zeta(2)*u/(1+u)**2
    v=s=mp.zero
    if axis==3:
        v=-q*(b-b0)
        s=-q*(h-h0+(ax+ay)*q*(b-b0)/2)
    for use,a,d,live,eta in ((cx and int(c[10])&4,ax,ay,axis==2,False),
                             (cy and int(c[10])&8,ay,ax,axis==1,c[5]in(3,5))):
        if not use:continue
        B,L=(b,h)if live else(b0,h0)
        v+=H*B
        s+=H*(L+d*q*B)-a*(H*H/2+(mp.polylog(2,u)if eta else 0))*B
    return v,s

def routes():
    for c in charts():
        if int(c[10])&2:yield c,1
        if not c[5]and int(c[10])&1:yield c,2
