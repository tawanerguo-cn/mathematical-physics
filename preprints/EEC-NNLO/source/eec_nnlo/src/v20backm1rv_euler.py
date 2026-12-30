"""Angular Euler blocks on a hard pole. Keep y=Y=1-u.
D=1-y*t, C=1-y*(1-t), f=t^(a*b)(1-t)^(c*b)D^(r*b).
J=a*b*int f/t, K=b*y*int f/D, T=b*y*int f/C.
All powers here are integers except those recorded as slopes."""
from v20backm1rv_moment import *
from v20backm1rv_face import S
from v20vseries_uvint import mon as gmon

@cache
def ang(rates,i,j,k,l):
    # t^i(1-t)^j D^k C^l * f; output (master,u,y,1+u).
    if not l:return {(m,q,p,0):w for (m,p,q),w in euler(rates,(i,j,k)).items()}
    out={}
    def add(aa,bb,cc,dd,x=1,pu=0,py=0,pg=0):
        for (m,p,q,g),w in ang(rates,aa,bb,cc,dd).items():put(out,(m,p+pu,q+py,g+pg),x*w)
    if l>0:
        add(i,j,k,l-1,1,1);add(i+1,j,k,l-1,1,0,1)
    elif k>0:
        add(i,j,k-1,l);add(i+1,j,k-1,l,-1,0,1)
    elif k<0:
        add(i,j,k+1,l,pg=-1);add(i,j,k,l+1,pg=-1)
    elif i<0:
        add(i,j,k,l+1,1,-1);add(i+1,j,k,l,-1,-1,1)
    elif j<0:
        add(i,j,k,l+1);add(i,j+1,k,l,1,0,1)
    elif j>0:
        add(i,j-1,k,l,1,0,-1);add(i,j-1,k,l+1,-1,0,-1)
    elif i>0:
        add(i-1,j,k,l+1,1,0,-1);add(i-1,j,k,l,-1,1,-1)
    elif l==-1:put(out,(2,0,-1,0),1/b)
    else:
        a,c,r=rates;h=b/(-l-1)
        add(-1,0,k,l+1,a*h,0,-1)
        add(0,-1,k,l+1,-c*h,0,-1)
        if r:add(0,0,-1,l+1,-r*h)
    return {k:v for k,v in out.items()if v}

@cache
def mats(system):
    a,c,r,X,Y=system
    I=s.eye(3)
    return {
      0:s.Matrix([[0,0,0],[-1,c+r,0],[-1,0,a]])+X*I,
      1:s.Matrix([[0,-a*r,0],[0,-a-c,0],[0,0,-a-c]])+Y*I,
     -1:s.Matrix([[0,0,0],[0,0,0],[0,r,r]])}
@cache
def init(system,side):
    a,c,r,X,Y=system
    f=s.Rational(1,c+r);g=s.Rational(1,a)
    if side:return ((Y,grat(a,c,a+c),s.Matrix([1,0,0])),)
    return ((X,grat(a,c+r,a+c+r),s.Matrix([1,f,g])),
            (X+c+r,grat(c,-c-r,-r),s.Matrix([0,-f,0])),
            (X+a,grat(a,-a,0),s.Matrix([0,0,-g])))
@cache
def step(system,side,j,n,k):
    rho,g,y=init(system,side)[j]
    M=mats(system)
    if not n:
        assert M[side]*y==rho*y
        return s.zeros(3,1)if k else y
    if not k:return s.zeros(3,1)
    v=(M[side]-rho*s.eye(3))*step(system,side,j,n,k-1)
    for m in range(n):
        h=step(system,side,j,m,k-1)
        v-=(M[1-side]+M[-1]/((2 if side else -1)**(n-m)))*h
    return v/n

@cache
def seed(system,w,j):
    if not w:return init(system,0)[j][2]
    return mats(system)[w[0]]*seed(system,w[1:],j)
@cache
def basisint(a,n,w):
    v={tuple(1-i for i in g[::-1]):(-1)**len(g)*c for g,c in gmon(w,a,n).items()}
    r=reduce(v)
    return sum((s.Rational(q)*BASIS[i]for i,q in r.items()),s.S.Zero)
@cache
def integ(system,a,n,k):
    v=s.zeros(3,1)
    for ell in range(k+1):
        for w in product((0,1,-1),repeat=ell):
            x=basisint(a,n,w)
            if not x:continue
            for j,(_,g,_)in enumerate(init(system,0)):
                if (h:=reg(g)[k-ell]):v+=x*h*seed(system,w,j)
    if a in (0,1) and n<0:
        for j,(rho,g,_)in enumerate(init(system,a)):
            assert rho
            for m in range(k+2):
                v+=s.Rational((-1)**abs(a*n),rho)*reg(g)[k+1-m]*step(system,a,j,-1-n,m)
    return s.expand(v)
def sides(system,p):
    d,y,i,j,c,f=p
    for (idx,u,h,g),q in ang(system[:3],i,j,f,c).items():
        for a,n,t in pf((u+d,h+y,g)):yield idx,a,n,t*q
def project(raw,chi):
    out={}
    for (c,m,p),w in raw.items():
        d,y,i,j,r,l=S[m]
        if r:
            i,j,r,l=j,i,l,r
            X,Y,t,h,C,D=p;p=X,Y,h,t,D,C
        system=chi+i,chi+j,l,2*chi+d,chi+y
        for idx,a,n,v in sides(system,p):
            put(out,(c,system,a,n,idx),v*w)
    return {k:v for k,v in out.items()if v}
def evaluate(D,hi=-2):
    out=defaultdict(lambda:s.S.Zero)
    for (c,system,a,n,idx),v in D.items():
        if v.val()>hi+1:continue
        for j,x in v.series(hi+1).items():
            for k in range(-1,1+hi-j):
                out[c,j+k]+=x*integ(system,a,n,k)[idx]
    return {k:s.expand(v)for k,v in out.items()if s.expand(v)}
def normloop():
    r,g=norm()
    w,h=gamma(((1,-1),(1,1),(1,1)),((1,2),))
    return r*w,combine(g,h)
def phase(V,hi):
    return {k:s.expand(x)for k,x in V.items()if x and k[1]<=hi}
def attach(V,hi):
    r,g=normloop();out=defaultdict(lambda:s.S.Zero)
    for (c,p),x in V.items():
        for j,y in r.series(hi-p).items():
            for k in range(1+hi-p-j):out[c,p+j+k]+=x*y*reg(g)[k]
    return phase(out,hi)
