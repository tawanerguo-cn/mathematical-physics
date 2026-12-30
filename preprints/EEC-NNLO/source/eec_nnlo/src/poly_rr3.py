"""C_F^2 T_F n_f primary RR. Analytic coefficients of the regulated multi-series."""
from phase_mom3 import *
from flow_tensor import table,TAU
import time,sys
def geom(n):
    return [0]+[(-1)**(k+1)*comb(n,k) for k in range(1,n+1)]
def gfun(t,n):
    return sum(d*t**(k-1) for k,d in enumerate(geom(n)) if d)
@lru_cache(None)
def mass(N,h=6):
    from flint import fmpz_poly
    return [int(x) for x in (fmpz_poly(geom(N))**h).coeffs()]
def contact(N,h=6):
    return sum(F(a,k) for k,a in enumerate(mass(N,h)) if a)
def octant(i,j,r):
    return F(factorial(i)*factorial(j)*factorial(r),factorial(i+j+r+2))
@lru_cache(None)
def antcoef(L):
    ans=[F(0)]*(2*L+1)
    for i,a in enumerate(geom(L)):
        if not i:continue
        for j,b in enumerate(geom(L)):
            if not j:continue
            ans[i+j]+=a*b*(2*octant(i-1,j-1,1)+octant(i+1,j-1,0)+octant(i-1,j+1,0))
    return ans
def intant(S,L):
    return sum(c*S**j for j,c in enumerate(antcoef(L)) if c)

def H(n):
    # integral x^(n-1)/(1+x); rational and log2 parts
    r,h=F(0),F(1)
    for j in range(1,n):r,h=F(1,j)-r,-h
    return r,h
def W(n):
    # moment of log²m-4 log m log(1+m)-4 Li2(-m)-pi²/3
    # L(n)=(log2-H(n+1))/n. W=2/n^3-4[L'+L/n].
    # H'(n+1)=(-1)^n [-pi²/12+sum_{j<=n} (-1)^(j+1)/j²]
    return (F(2,n**3)+F(4*(-1)**n,n)*sum(F((-1)**(j+1),j*j) for j in range(1,n+1)),
             F(-(-1)**n,3*n))
@lru_cache(None)
def massmoment(n):
    r=F(5,n)-F(5,n+2)-F(3,n*n)-F(4,(n+1)**2)-F(3,(n+2)**2)
    c=F(0)
    for i,d in enumerate((1,2,1)):
        u,v=W(n+i);r+=d*u;c+=d*v
    return r,c

@lru_cache(None)
def terms(n):
    # x=s15, y=s25; u=s34. Remove x y u² (or u² in four-body Born).
    name='P' if n==5 else 'B'
    e=sij(n)
    Z=ctx(n).constant(0)
    x=e.get((0,4),Z);y=e.get((1,4),Z);u=e[2,3]
    def pair(i):return (e.get(tuple(sorted((i,2))),Z)+e.get(tuple(sorted((i,3))),Z))/2
    def diff(i):return (e.get(tuple(sorted((i,2))),Z)-e.get(tuple(sorted((i,3))),Z))/2
    a,b,g=map(pair,(0,1,4))
    raw=[e[0,1]/2,x/2,y/2,a,b,g,u,ctx(n).constant(1)]
    pol=[diff(i) for i in [0,1,4]]+[Z]
    spin=[u,-u]+[-pol[i]*pol[j] for i,j in TAU]
    prop={3:2*a+u,4:x+2*a+2*g+u,6:2*b+u,7:y+2*b+2*g+u}
    den,mon,mat=table(name)
    w=[raw[i]*raw[j]*raw[k] for i,j,k in mon]
    p={}
    for d,alpha in zip(den,mat.reshape(len(den),12,-1)):
        t=Z
        for f,row in zip(spin,alpha):
            if f:
                t=t+f*sum(int(c)*v for c,v in zip(row,w) if c)
        d=list(map(int,d))
        if n==5:
            for j,v in [(2,x),(5,y)]:
                k=d.count(j)
                if k>1:
                    q,r=divmod(t,v)
                    assert not r
                    t=q
                elif not k:t=t*v
        key=tuple(k for k in d if k in prop)
        p[key]=p.get(key,Z)+t*F(2,32 if n==5 else 16)
    return p,prop
def polys(n,N,L,K,h=6):
    p,prop=terms(n)
    w={k:gfun(v,K) for k,v in prop.items()}
    t=ctx(n).constant(0)
    for k,v in p.items():
        for j in k:v=v*w[j]
        t=t+v
    e=sij(n)
    u=e[2,3]
    if n==5:ant=gfun(e[0,4],L)*gfun(e[1,4],L)
    else:ant=intant(e[0,1],L)
    return t*ant*u**(h-2)*gfun(u,N)**h

def sectors(n):
    if n==4:return {'ab':(0,1,1),'ad':(0,2,4),'dd':(2,3,1)}
    return {'ab':(0,1,1),'ag':(0,4,2),'ad':(0,2,4),'gd':(4,2,2),'dd':(2,3,1)}
def weights(n,P):
    rows={}
    for key,(i,j,w) in sectors(n).items():
        # prefer the unmeasured gluon, then an unmeasured primary quark
        spec=next(k for k in [4,1,0] if k not in (i,j)) if n==5 else None
        part=reduce_pair(P,n,i,j,spec)*w
        rows[key]=dump(transform(part,n))
    return rows
def born_power(z,j):
    # L[T S^j] equals sum of q qbar and both qg pair measurements
    z=mp.mpf(z)
    def term(a,b,c):
        # integral J (1-t)^a ((1-z)t/D)^b (zt(1-t)/D)^c
        h=3+b+c;k=3+a+c
        return rat(beta(h,k))*(1-z)**b*z**c/2*hypergeom(h,h+k,z,mp.dps)
    return (term(1,-1,j)+term(-1,1,j)+2*term(-1,-1,j+1)
       +2*(term(1,j,-1)+term(-1,j,1)+2*term(-1,j+1,-1)))
def KM(z,N,h=6):
    return mp.mpf(2)/3*mp.fsum(a*born_power(z,j)*(rat(massmoment(j)[0])+mp.pi**2*rat(massmoment(j)[1]))
      for j,a in enumerate(mass(N,h)) if a)
def gen(N,L,K,h=6):
    t=time.time()
    d=dict(N=N,L=L,K=K,h=h)
    for n,key in [(5,'real'),(4,'sub')]:
        P=polys(n,N,L,K,h)
        print('expand',n,N,L,K,h,len(P),time.time()-t,flush=True)
        d[key]=weights(n,P)
        print('project',n,[len(v) for v in d[key].values()],time.time()-t,flush=True)
    return d
def sample(data,z):
    with mp.workdps(55):
        return {p:{k:mp.nstr(evaluate(read(v),z),38) for k,v in data[p].items()} for p in ['real','sub']}
def run(args):
    N,L,K,h=args
    d=gen(*args)
    d['point']={s:sample(d,s) for s in ['0.05','0.25','0.5','0.75','0.95']}
    print(d['point']['0.5'])
    (ROOT/('results/rr3_%d_%d_%d_%d.json'%tuple(args))).write_text(json.dumps(d,allow_nan=False)+'\n')
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or [1,1,1,6])
