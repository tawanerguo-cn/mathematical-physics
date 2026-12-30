"""Bivariate Laurent jet of Gamma products and the transverse spin reduction."""
import v20backrad_high as high
from v20backrrone import *
from v20backrad_high import jet,Hn,H,coeff,convert
from v20input import colors
from flint import fmpq_mpoly_ctx as Ctx
from math import factorial,comb

ZERO=P([])
def unit(j):return P([0]*j+[1])
def shift(v,k):return jet(v*unit(k))
def at(v,i):return v.get(i,ZERO)
def mul(*f):
    T={0:one}
    for h in f:
        C=defaultdict(lambda:P([]))
        for i,x in T.items():
            for j,y in h.items():
                if -2<=i+j<=2:C[i+j]+=jet(x*y)
        T=C
    return T

def zetas(u,v):
    high.setzeta(u,v)
    for f in (gamma,beta,bubble,outer,full_gamma,base_slope,log_slope):
        f.cache_clear()

@cache
def base_slope(n,s):
    return P([0,H(n-1 if n>0 else -n)]+[
        (s**(i-1))*((-1)**i*high.ZETA[i]+((-1)**(i-1)if n>0 else 1)*Hn(n-1 if n>0 else -n,i))
        for i in range(2,5)])
@cache
def log_slope(n,s):
    return P([0,0]+[
        (i-1)*s**(i-2)*((-1)**i*high.ZETA[i]+((-1)**(i-1)if n>0 else 1)*Hn(n-1 if n>0 else -n,i))
        for i in range(2,5)])

@cache
def gamma(r,num,den):
    """b^r * products Gamma(n+(s+tau*t)b), Euler factor removed; keep three tau orders."""
    lead=Q(1);L=P([]);M=P([]);Z=P([]);u=0
    for sign,A in ((1,num),(-1,den)):
        for n,s,t in A:
            q=coeff(n)
            J=base_slope(n,s);J1=log_slope(n,s)
            if n<=0:
                r-=sign
                if s:
                    q/=s
                    J-=Q(1,s);J1+=Q(1,s*s)
                else:
                    if not t:
                        if sign<0:return {}
                        raise ZeroDivisionError((n,s,t))
                    q/=t;u-=sign
            lead=lead*q if sign==1 else lead/q
            L+=J*(sign*s)
            M+=J*(sign*t)
            Z+=J1*(sign*t*t)
    assert r>=0,(r,num,den)
    if r>4 or u>2:return {}
    p=[lead]
    for j in range(1,5-r):
        p.append(sum(L[i]*p[j-i]for i in range(1,j+1))/j)
    A=P([0]*r+p)
    return {a:h for a,h in ((u,A),(u+1,jet(A*M)),(u+2,jet(A*(Z+M*M)/2)))if a<=2 and h}

@cache
def beta(j,p,t=1,a=2):
    # b*B(j+tau*b*t,-j-p+a*b-tau*b*t)
    return gamma(1,((j,0,t),(-j-p,a,-t)),((-p,a,0),))
@cache
def bubble(x,y,tx=0,ty=0):
    # b * G(-x-tx*b*tau,-y-ty*b*tau), G convolution.
    return gamma(1,((1+x,1,tx),(1+y,1,ty),(-x-y-1,-1,-tx-ty)),
                 ((-x,0,-tx),(-y,0,-ty),(2+x+y,2,tx+ty)))

@cache
def outer(z,m,tz=0,tm=0):
    # b*G(-z-tz*b*tau,-m-h-tm*b*tau).
    return gamma(1,((1+z,1,tz),(2+m,2,tm),(-z-m-2,-2,-tz-tm)),
                 ((-z,0,-tz),(-m-1,-1,-tm),(3+z+m,3,tz+tm)))

@cache
def full_gamma(x,y,z,tx=0,ty=0,tz=0):
    # Integral of powers X^x Y^y Z^z at fixed t1+t2+t3=e, normalized by b^2.
    return gamma(2,((1+x,1,tx),(1+y,1,ty),(1+z,1,tz),(-2-x-y-z,-2,-tx-ty-tz)),
                 ((-x,0,-tx),(-y,0,-ty),(-z,0,-tz),(3+x+y+z,3,tx+ty+tz)))

@cache
def spins(l,t,j):
    """Scalarize (2u.t2)^l (2u.t3)^t (2t2.t3)^j at fixed p=t2+t3.
    X=t2^2/p^2, Y=t3^2/p^2, U=u^2, S=p^2. Preserve the isotropic trace 1/(1+2b).
    """
    assert 0<=l+t<=2
    R=Ctx.get(('U','S','X','Y'))
    U,S,X,Y=R.gens()
    D=1-U-S;A=(1+X-Y)/2
    B=S**j*(1-X-Y)**j
    first=B*(A*D)**l*((1-A)*D)**t
    rest=B*(-1)**t*(4*U*S-D**2)*(X-A**2)if l+t==2 else R.constant(0)
    inverse=P([(-2)**i for i in range(5)])
    val=defaultdict(lambda:P([]))
    for f,q in ((first,one),(rest,inverse)):
        for d,v in f.terms():val[tuple(map(int,d))]+=q*v
    return tuple((key,p)for key,p in val.items()if p)

def read(free,k):
    for c,rt,h,p in json.loads(path(free,k).read_text(encoding='utf8')):
        yield c,tuple(rt),tuple(h),P(list(map(Q,p)))

def spin(z,x,y,l,t,j,u,v,p,q,c,a):
    for (dz,ds,dx,dy),w in spins(l,t,j):
        yield (z+dz,x+y+a+c+ds,x+dx,y+dy,u,v,p,q,c,a),w

def results_table(W):
    return {str(k):{color:{str(j-4):str(convert([w[k,c][j]for w in W])) for j in range(5)}
        for c,color in enumerate(colors)}for k in (2,3)}
def expand(name,evaluate,*args):
    W=[]
    for a,c in ((0,0),(1,0),(-1,0),(0,1)):
        zetas(a,c)
        T=evaluate(*args)
        W.append(T)
        print(name,a,c,[str(T[2,i][0])for i in range(7)],flush=True)
    out=results_table(W)
    (results/f'v20backrrone_{name}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
