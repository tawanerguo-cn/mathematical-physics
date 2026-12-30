"""Singlet ggg cut of the a^3 EEC normalized to Born. All variables real in (0,1)."""
import mpmath as m


def box(x,y,w):
    return m.polylog(2,y+w)+m.polylog(2,x+w)+m.log(x)*m.log(y)-m.zeta(2)


def alpha(x,y,w):
    lx,ly=m.log(x),m.log(y)
    d=box(x,y,w)
    def f(a,b,la,lb):
        return 2*(b*(1/(a+w)-1/w)-a*(2*b+w)/w**2*la-a*b*(w+(a+w)*(2*b+w))/(a+w)**2/w**2*lb-a*(2*b*b+2*b*w+w*w)/w**3*d)
    c=2*(x*(1/(y+w)-2/w)*lx+y*(1/(x+w)-2/w)*ly-(x*(y+w)+y*(x+w))/w**2*d)
    return c, f(x,y,lx,ly),-f(y,x,ly,lx)


def single(x,y,w):
    c,r,s=alpha(x,y,w)
    a,b=x+w,y+w
    return ((w+2*x*y)*c*c+w*((a*r)**2+(b*s)**2 - 2*c*(a*r-b*s)+2*(x*y-w)*r*s))/(8*x*y)


def H(x,y,w):
    return 4+2*(single(x,y,w)+single(w,x,y)+single(y,w,x))


def singlet_factor(nc=3,charges=(2,-1,-1,2,-1)):
    """Common d^{abc} d^{abc} / Nc times (sum e)^2 / sum e^2."""
    q=[m.mpf(e) for e in charges]
    if type(nc) is not int or nc<2 or not sum(e*e for e in q):
        raise ValueError('Use Nc>=2 and at least one nonzero charge')
    return (nc*nc-1)*(nc*nc-4)*sum(q)**2/(nc**2*sum(e*e for e in q))


def reference():
    """The inclusive ggg coefficient from 2211.08446 (3.61), color stripped."""
    return (-m.mpf(31)/12+41*m.pi**2/144-8*m.zeta(3)/3+7*m.pi**4/720
            -m.pi**2*m.zeta(3)/6+25*m.zeta(5)/6)


def all_plus(z):
    """Both all-plus and all-minus helicities. The singlet color-charge factor is stripped."""
    z=m.mpf(z)
    if not 0<z<1: raise ValueError('open interval required')
    return m.hyp2f1(3,3,6,z)/240


def protected_h(x,y,w):
    # Recover x+y+w=1 to working precision even for tiny invariants.
    args=[x,y,w]
    j=max(range(3),key=args.__getitem__)
    extra=15+int(-5*m.log10(min(args)))
    with m.extradps(extra):
        args[j]=1-(args[(j+1)%3]+args[(j+2)%3])
        return H(*args)


def legendre(n):
    q,w=m.gauss_quadrature(n,'legendre')
    return [((q[i]+1)/2,w[i]/2) for i in range(n)]


def direct(z,n=60):
    """Color stripped. Independent Dalitz delta integral, fixed Gaussian quadrature order."""
    z=m.mpf(z)
    if not 0<z<1: raise ValueError('open interval required')
    T=1/(1+m.sqrt(1-z))
    def f(u):
        t=T*u**5
        b=1-z*t
        x,y,w=z*t*(1-t)/b,(1-z)*t/b,1-t
        return 5*T*u**4*t**2*w**2/b**3*protected_h(x,y,w)/16
    return m.fsum(f(u)*v for u,v in legendre(n))


def dalitz(n=20):
    """Independent inclusive x,y integration and moments, with x<y<w sector."""
    grid=legendre(n)
    tot=ct=moment=plus=first=m.mpf(0)
    for U,a in grid:
        u=U**6
        for V,b in grid:
            v=V**4
            w=1/(1+v+u*v)
            x,y=u*v*w,v*w
            jac=a*b*6*6*4*U**5*V**3*v*w**3/48
            measure=jac*protected_h(x,y,w)
            tot+=measure
            ct+=measure*((x+y)**2+(x+w)**2+(y+w)**2)/4
            plus+=4*jac
            for i,j,k in ((x,y,w),(y,w,x),(w,x,y)):
                zz=i/((i+j)*(i+k))
                first+=measure*i/2
                moment+=measure*i*(1-zz)/2
    return {'inclusive':tot,'self_contact':ct,'first_moment':first,'z(1-z)':moment,
            'all_plus_inclusive':plus}
