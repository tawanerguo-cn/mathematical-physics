"""Adjacent double-soft term in the hard-first atlas. Both angular radii reduced to one."""
from mpmath import mp
from v20np5fa_kernels import save,load

def moment(p,q,b,order=2):
    """Return I, U, M, J, R(|b|) for the even subtracted double-soft density."""
    p=mp.mpf(p);q=mp.mpf(q)
    C=1-3*p-q
    d=p-q
    B=abs(b)
    X=mp.exp(-B)
    L=mp.log1p
    D=lambda t:mp.polylog(2,-t)
    T=lambda t:mp.polylog(3,-t)
    if abs(d)<=mp.eps*64*max(p,q):
        I=2*C/p
        H=C/p*L(X)
        H1=-C/p*X/(1+X)
        H0=C/p*(D(X)-D(1)) if order==2 else 0
    else:
        a=mp.sqrt(p/q)
        c=(C+p*(p+q))/d
        I=2*(c*mp.log(p/q)-2*p)
        H=c*(D(X/a)-D(X*a))-p*(L(X/a)+L(X*a))
        H1=c*(L(X/a)-L(X*a))+p*(X/(a+X)+X*a/(1+X*a))
        H0=0
        if order==2:
            H0=c*(T(1/a)-T(X/a)-T(a)+T(X*a))-p*(D(X/a)-D(1/a)+D(X*a)-D(a))
    U=I+2*H1 if b>=0 else -2*H1
    J=B*I+4*H
    M=(J+b*I)/2
    R=B*B*I/2+4*H0
    return I,U,M,J,R

def projected(p,q,h,d):
    I,U,M,J,R=moment(p,q,h-d,1)
    return U-4*d,-2*M-2*d*U+4*d*d

def analytic(p,q,a,ell,g,angle=0):
    h=(ell-a)/2
    I,_,_,J,R=moment(p,q,h)
    B=(g-(a+ell)/2)*I-4*ell*g+2*ell*ell+4*a*ell
    T=-2*R+2*(max(a,ell)-g)*J+((a-2*g)*h-g*(g-ell))*I
    V=8*ell**3/3-2*a*ell**2+4*ell*(a*a+g*g-a*g-g*ell)+4*max(0,a-ell)**3/3
    return B,T+V+angle*B

def reduced(x,ell,second=False):
    g=mp.log1p(x)-mp.zeta(2)*x/(1+x)**2
    p=1/x if second else x
    q=mp.exp(ell)/x if second else mp.exp(ell)
    a=mp.zero if second else mp.log(x)
    return analytic(p,q,a,ell,g,mp.log(x)if second else 0)

def reference(x,ell,second=False,n=16):
    """Test by integrating the piecewise log y after the type-2 product substitution."""
    g=mp.log1p(x)-mp.zeta(2)*x/(1+x)**2
    p=1/x if second else x
    q=mp.exp(ell)/x if second else mp.exp(ell)
    a=mp.zero if second else mp.log(x)
    alpha=mp.log(x)
    h=(ell-a)/2
    z,w=mp.gauss_quadrature(n,'legendre')
    A,B=projected(p,q,h,0)
    C,D=projected(p,q,h+a,ell)
    s=g*A+(g-ell)*C
    f=g*(B+(alpha-g)*A)+(g-ell)*(D+(alpha-g+ell)*C)
    def add(lo,hi,fun):
        nonlocal s,f
        if hi<=lo:return
        for j in range(n):
            u=(hi+lo+(hi-lo)*z[j])/2
            b,d=fun(u)
            s+=(hi-lo)*w[j]*b/2
            f+=(hi-lo)*w[j]*d/2
    def left(u):
        b,d=projected(p,q,h,u+ell)
        return b-A,d-B+(alpha+2*u)*(b-A)
    def right(u):
        b,d=projected(p,q,h+a,u+a)
        return b-C,d-D+(alpha+2*u)*(b-C)
    def mid(u):
        b,d=projected(p,q,h+u,max(u,ell))
        return b,d+alpha*b
    add(-ell,0,left)
    add(ell-a,0,right)
    add(a,min(ell,0),mid)
    add(max(a,ell),0,mid)
    return s,f

def check():
    with mp.workdps(47):
        out=[]
        for x,L in [('.36','1.82'),('.36','.71'),('.64','.21'),('.49','.49'),('.25','1')]:
            u=mp.mpf(x);ell=mp.log(mp.mpf(L))
            for sec in (False,True):
                B,F=reduced(u,ell,sec)
                b,f=reference(u,ell,sec,18)
                err=max(abs(B-b),abs(F-f))
                out.append(dict(x=x,L=L,second=sec,closed=[float(B),float(F)],direct=[float(b),float(f)],
                                max_error=float(err)))
        j=mp.mpf(load('joint1d')['total'])
        leading=j/2+8*mp.zeta(3)
        print('charted half line',leading,'max',max(v['max_error']for v in out),flush=True)
        assert max(v['max_error']for v in out)<1e-19
        save('halfline',dict(one_order_single_pole=mp.nstr(leading,19),checks=out))
if __name__=='__main__':check()
