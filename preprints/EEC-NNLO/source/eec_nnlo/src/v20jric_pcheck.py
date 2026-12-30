"""Independent checks using a Gauss integral prior to the finite binomial reduction."""
from v20jric_p import *
from v20jric_d import weights,system
from mpmath import mp
from math import comb,prod
def nmp(v):return mp.mpf(str(v.numerator))/mp.mpf(str(v.denominator))
def rv(t,x):return nmp(t.u(x)/t.v(x))
def check(j,bp,point):
    b=nmp(bp);x,y,a,d,h,c=map(nmp,point)
    S=1+x+y;H=1+h;C=1+a+h*c;U=x*H+y;D=C*U+H;L=C*y+H
    p0=norm()[0];sig=1 if j==0 else -2;delta=int(j==0)
    target=mp.fsum(rv(z,bp)*prod(A**i for A,i in zip((x,y,S,a,U,D,L),pw))for pw,z in rows(j).items())
    target*=U**(-3*(1-delta)*b)*D**(2*b)*L**(-3*delta*b)*mp.gamma(1-2*b)
    pieces=[]
    def gauss(n,m):
        J=3-n-m;g=3*delta*b-m
        def one(k):
            B=3-2*b-k+g;A=B-b
            return comb(J,k)*(-a)**(J-k)*mp.gamma(2-b)/mp.gamma(2-b-k)*mp.gamma(B)*D**(g-B)*L**(-g)*U**A*mp.gamma(b-g)/mp.gamma(b)*mp.hyp2f1(-A,g,b,x*H**2/(U*L))
        return mp.fsum(one(k)for k in range(J+1))
    cache={}
    for pw,nu,eta,A,tag,val in last(1,j):
        n,q,m,ix,iy,ir,iv,*_=map(int,pw)
        if (n,m)not in cache:cache[n,m]=gauss(n,m)
        pieces.append(rv(val,bp)*x**(ix-delta)*y**iy*(1+y)**iv*S**(-ix-iy-ir-iv)*cache[n,m])
    core=-rv(p0,bp)*sig*b/(4*b-2)*mp.fsum(pieces)
    err=abs(target-core)/(1+abs(core))
    if err>=mp.mpf('1e-53'):raise ValueError(j,target,core,err)
    return [j,str(bp),list(map(str,point)),str(target),str(core),str(err)]

def dcheck(bp,point):
    b=nmp(bp);x,y,a,d,h,c=map(nmp,point)
    S=1+x+y;A=1+a;H=1+h;C=A+h*c;U=H*x+y;D=C*U+H;L=C*y+H
    B=A*S/a
    V=mp.hyp2f1(1,b,2*b,1-B)
    target=mp.fsum(rv(v,bp)*prod(z**k for z,k in zip((x,y,S,a,U,D,L),key))for key,v in rows(0).items())
    target*=2/b*V*A/a/(1+x)/(1-c)
    g=mp.hyp2f1(1,b,1+2*b,1-B)/2
    def poly(q):
        return sum(nmp(v)*prod(t**int(p)for t,p in zip((x,y,a,d,h,c,1),k))for k,v in q.terms())
    ans=mp.fsum(rv(v,bp)*g**idx*prod(poly(q)**k for q,k in key)for key,idx,v in weights())
    err=abs(target-ans)/(1+abs(target))
    assert err<mp.mpf('1e-53'),(bp,target,ans,err)
    return [str(bp),str(target),str(ans),str(err)]
def eulercheck(j,bp,ratio):
    # Evaluate the actual Euler integral in c. Removing the algebraic endpoint
    # by u=(1-c)^(sigma*b) avoids a quadrature precision loss.
    v=(1 if j==0 else -2)*nmp(bp)
    assert v>0
    t=nmp(ratio)
    exact=mp.hyp2f1(1,v,1+v,1/(1+t))/(1+t)
    test=mp.quad(lambda u:1/(1+t-u**(1/v)),[0,1])
    err=abs(exact-test)/(1+abs(exact))
    assert err<mp.mpf('1e-53')
    return [j,str(bp),str(t),str(exact),str(test),str(err)]
def run():
    mp.dps=72
    gauss=[];initial=[]
    for w in ((2,3,4,7,5,2),(5,8,2,1,9,3)):
        point=tuple(Q(k+1,5)for k in w)
        for bp in (Q(2,13),Q(3,17),Q(-1,19)):
            for j in (0,2):gauss.append(check(j,bp,point))
            initial.append(dcheck(bp,point))
    euler=[eulercheck(j,bp,r)for j,bp in ((0,Q(1,13)),(2,Q(-1,17)))for r in (Q(1,4),Q(2,3),Q(4,3))]
    d=dict(gauss=gauss,d_axis=initial,euler=euler)
    print([(k,len(v),max(mp.mpf(t[-1])for t in v)) for k,v in d.items()])
    (results/'v20jric_p_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
