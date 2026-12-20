"""Both nonzero circle residues and their regulator logs from four-leg projections."""
from v20mixsphere import *
from mpmath import mp
from math import comb

@lru_cache(None)
def four():
    from v4b_codegen import regular
    out=[]
    for k,d in enumerate(regular()):
        terms={tuple(map(int,h)):str(c) for h,c in d[0].terms()}
        assert all(sum(h)==7+k for h in terms)
        out.append(terms)
    return out
def numer(k,A,B,u,v,F):
    """G_k times w(1-w), w the first v fraction."""
    p=[mp.zero]*9
    scale=1/((A+F)*(B*(u+v)+F))**2
    for (i,j,l,h,t,g),x in four()[k].items():
        val=mp.mpf(x)*(A*B)**i*A**(j+l-2)*B**(h+t-2)*u**(h-1)*v**(t-1)*F**(g-k)*scale
        for b in range(l+1):
            p[j+b]+=val*comb(l,b)*(-1)**b
    if k:
        H=A*B+A+B*(u+v)+F
        val=scale*(A*B/F)**2*H
        for j,y in enumerate((u*u,-2*u*(u+v),(u+v)**2),1):
            p[j]+=val*y
            p[j+1]-=val*y
    return p
def average(p,a,b):
    """Average f=P(w)/w/(1-w) and f log(w(1-w)), w=a+b cos(theta)."""
    p=list(p)
    w=[mp.zero]*len(p);w[0]=p.pop()
    while p:
        w=[q*a+b*((w[j-1] if j else w[1])+(w[j+1] if j+1<len(w) else mp.zero))/2 for j,q in enumerate(w)]
        w[0]+=p.pop()
    e=mp.sqrt(a*a-b*b);f=mp.sqrt((1-a)**2-b*b)
    s,t=-b/(a+e),b/(1-a+f)
    def moment(n,x,y):
        # sum_{m>0} y^m/m (x^{|n-m|}+x^{n+m})
        c=-mp.log1p(-x*y)
        return x**n*c+x**(-n)*mp.fsum([c]+[(x**(2*(n-m))-1)*(x*y)**m/m for m in range(1,n+1)])
    c0=c1=mp.zero
    for n,q in enumerate(w):
        q=q*(2 if n else 1)
        c0+=q*(s**n/e+t**n/f)
        c1-=q*sum(moment(n,x,y)/r for x,r in [(s,e),(t,f)]for y in [s,t])
    return c0,c0*mp.log((a+e)*(1-a+f)/4)+c1

def edge(a,dps=50,pure=False):
    with mp.workdps(dps):
        Z,A,B,u,i,j=map(mp.mpf,a)
        U=1-u
        H=A*B+A+B+Z
        out=np.zeros((4,2))
        x=i/U
        factor=(A*B)**2*2*(1-x+x*x)**2/(x*(1-x)*Z*U)
        base=u*x*(1-x)*U*(Z*U)/H**3
        v=(1-Z)*u+Z*U
        b=2*mp.sqrt((1-Z)*u*Z*U)
        f,k=average(numer(0,A,B,u,U,Z),v,b)
        if not pure:out[3]=float(factor*f),float(factor*(k+f*mp.log(base)))
        legs=[u,i,j]
        for h in range(3 if pure else 1):
            u,i,j=legs[h:]+legs[:h]
            if Z<=u:continue
            U=1-u
            x=A/(A+u)
            factor=(A*B)**2*(1+x*x)/((1-x)*A*Z*U)
            v=((1-Z)*i+(Z-u)*j)/U**2
            b=2*mp.sqrt((1-Z)*i*(Z-u)*j)/U**2
            f,k=average(numer(0 if pure else 1,A+u,B,i,j,Z-u),v,b)
            if pure:
                factor/=3
                base=u*(Z-u)*i*j/H**3
                extra=1
            else:
                base=u*(Z-u)**2*mp.sqrt(i*j)/H**3
                extra=mp.mpf('.5')
            out[h]=float(factor*f),float(factor*(extra*k+f*mp.log(base)))
    return out
