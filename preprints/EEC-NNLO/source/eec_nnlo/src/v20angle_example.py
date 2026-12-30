"""A UV source with one exact pole-projection and three nontrivial integrals."""
from v20angle_disk import *
from flint import fmpq_series as Ser,arb
from pathlib import Path
from itertools import islice
import json
res=Path(__file__).resolve().parents[1]/'results'
R0=(-5760,6240,-1200,100,78,-190,63)
def load():
    f=family('UV',14);g=f.basis();V=g[f.cones(g)[9]]
    row=next(islice(f.expanded(),22,None))
    C=Cone(f,V,Q(1,2));A=Disk(C,row);B=A.B
    assert B.a==(3,2,2,0)and B.slope[-1]==1 and B.power==(1,3,-2,6)
    assert B.factor[0]==B.factor[1]==0 and B.factor[2]==360
    Z=Ctx.get(('x','t','s','z'))
    x,t,s,z=Z.gens()
    def reduce0(p):return Z.from_dict({tuple(int(a)for a in r[:-1])+(0,):v for r,v in p.items()if not r[-1]})
    phi=z*2-1
    K=reduce0(B.P[3])+phi*reduce0(profile(f.P[3],V,C.B[:,3]))
    L=[]
    for k in row[-1]:
        o,p=C.jet(k)
        D=profile(f.s[k[0]][k[1]],V,o)
        L.append(reduce0(p)+phi*reduce0(D))
    assert list(map(reduce0,B.P[:3]))==[1,1+x,1]
    assert K==(1+t)*(x+1-z+z*s)
    assert L==[(1+t)*(x+1-z),z,x+1-z+z*s]
    return A
def closed(z):
    z=arb(rational(z))
    return 11*sum(t*z**i for i,t in enumerate(R0))/(24576*z**4*(z-2))+55*(z-3)*(z-1)/(64*z**5)*((1-z)/(1-z/2)).log()
def angular(N):
    """Return the rational and log(2/3) columns of the scaled angular series."""
    cap=ctx.cap
    try:
        ctx.cap=N+1
        w=Ser([0,1]);z=(1+w)**2/(2*(1+w*w));phi=(1+w*w)**3
        h=2*(1-w).log()-(1-w*Q(2,3)+w*w).log()
        t=11*sum(v*z**i for i,v in enumerate(R0))/(24576*z**4*(z-2))
        x=55*(z-3)*(z-1)/(64*z**5)
        y=(t+x*h)/phi
        x=x/phi
        return [(y[i],x[i])for i in range(N+1)]
    finally:ctx.cap=cap
def local(n):
    """Independent z series directly in the two integration fractions."""
    if n<1:return Q(0)
    def F(a):return (1-Q(1,2)**a)/a
    return Q(165,16)*(F(n+3)-2*F(n+4)+F(n+5))*(Q(1,2)if n==1 else Q(n+2,12))
def local_sum(z,N):
    y=rational(z)
    x=arb(y)
    v=arb(0)
    for j in range(N,0,-1):v=(v+arb(local(j)))*x
    # Since int_0^1 y^(n+2) (1-y)^2 dy <= 2/(n+3)^3.
    return v+arb(0,arb(Q(55,32))*x**(N+1)/((N+4)**2*(1-x)))
def disk_sum(A,T,z,N,R):
    assert len(T)>N
    val=series(T[:N+1],z)
    err=A.remainder(z,N,1,R)
    return (1+omega(z)**2)**3*(val+arb(0,err))
def check():
    ctx.dps=115
    A=load()
    coef=angular(1280)
    log=arb(Q(2,3)).log()
    T=[arb(p)+arb(q)*log for p,q in coef]
    rows=[]
    for i,N in [(1,1280),(5,480),(10,280),(25,168),(50,0),(75,168),(90,280),(95,480),(99,1280)]:
        z=Q(i,100)
        R=Q(19,20)if N>300 else Q(17,20)
        val=disk_sum(A,T,z,N,R)
        y=closed(z)
        x=local_sum(z,15000 if i>=99 else 3100 if i>90 else 1600 if i>=75 else 320)
        print(i,N,y.mid().str(17,radius=False),float(val.rad()),float(x.rad()),flush=True)
        assert val.overlaps(y)and x.overlaps(y)
        assert val.rad()<arb('1e-29')and x.rad()<arb('1e-36')
        rows.append(dict(z=str(z),N=N,R=str(R),disk=val.str(58),tail_and_rounding=str(val.rad()),closed=y.str(58),direct_series=x.str(58)))
    return dict(source=['UV',14,9,22],order=1,disk_basis=['1','log(2/3)'],first_coefficients=[list(map(str,u))for u in coef[:24]],tests=rows)
if __name__=='__main__':
    (res/'v20angle_example.json').write_text(json.dumps(check(),indent=1)+'\n',encoding='utf8')
