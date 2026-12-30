"""High-precision scalar evaluation for the joint soft-collinear stress test."""
from mpmath import mp
from primary_sub import born_coefficients, antenna
from abrr_wick import matrix, TAU
from functools import lru_cache

def dot(p,q):
    return p[0]*q[0]-sum(p[j]*q[j] for j in (1,2,3))

@lru_cache(None)
def terms():
    den,mon,M=matrix(4)
    return [(d,[(j,mon[k],int(q)) for j,row in enumerate(M[i]) for k,q in enumerate(row) if q])
            for i,d in enumerate(den)]

def B4(p,u):
    a,b,c,d=p
    k=c+d
    n=(c-d)/mp.sqrt(u)
    h,t,r,s,v=born_coefficients(2*dot(a,k)+u,2*dot(b,k)+u,u,2*dot(a,b))
    x,y=dot(n,a),dot(n,b)
    return 2/u*(h-t-r*x*x-s*x*y-v*y*y)

def P5(p,u):
    a,b,c,d,g=p
    K=c+d
    n=(c-d)/mp.sqrt(u)
    A,B,C=dot(a,K),dot(b,K),dot(g,K)
    X,Y=2*dot(a,g),2*dot(b,g)
    den=[None,None,X,2*A+u,X+2*(A+C)+u,Y,2*B+u,Y+2*(B+C)+u]
    raw=[dot(a,b),X/2,Y/2,A,B,C,u]
    t=[dot(n,v) for v in [a,b,g]]
    proj=[1,-1]+[-t[i]*t[j] for i,j in TAU]
    return 2/u*sum(sum(proj[j]*q*mp.fprod(raw[k] for k in mon) for j,mon,q in rows)
                   /mp.fprod(den[k] for k in d) for d,rows in terms())

def C(p):
    out=0
    for i,a in enumerate(p):
        for b in p[:i]:
            h=dot(a,b)
            out+=6*h*(1-h/(2*a[0]*b[0]))
    return out

def local_C(v,u,paired=True):
    """Take decimal strings or mpf input, set mp.dps externally."""
    r,t,a,b,rho,beta,ang=map(mp.mpf,v)
    u=mp.mpf(u)
    smax=(1-mp.sqrt(u))**2
    S=smax*r
    E=(1+u-S)/2
    k=mp.sqrt(E**2-u)
    ct=2*t-1
    st=mp.sqrt(1-ct**2)
    q=mp.matrix([1-E-k*ct,mp.sqrt(S)*st,0,(1-E)*ct-k])/2
    qb=mp.matrix([1-E+k*ct,-mp.sqrt(S)*st,0,-(1-E)*ct-k])/2
    mu=2*a-1
    h=mp.sqrt(u*(1-mu*mu))
    d=mp.matrix([E+k*mu,h*mp.cospi(2*b),h*mp.sinpi(2*b),k+E*mu])/2
    db=mp.matrix([E,0,0,k])-d
    p4=[q,qb,d,db]
    x=rho*beta
    y=rho*(1-beta)
    l=(1-rho)/(1-x)
    g=y/(1-x)
    w=mp.sqrt(S*x*l*g)
    co=w*mp.cospi(2*ang)
    si=w*mp.sinpi(2*ang)
    ku=mp.matrix([k*st*co/mp.sqrt(S),ct*co,si,-(1-E)*st*co/mp.sqrt(S)])
    def R(ku):
        p=[l*q+x*g*qb+ku, (1-x)*qb, d, db, g*q+x*l*qb-ku]
        return S*P5(p,u)*C(p)
    V=2*antenna(x,y)*B4(p4,u)*C(p4)
    real=(R(ku)+R(-ku))/2 if paired else R(ku)
    return 2*k*smax*rho*(real-V)/32
