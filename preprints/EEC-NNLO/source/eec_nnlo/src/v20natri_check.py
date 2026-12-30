"""Independent real-b checks of the FAf labelled triple using an angular beta integral."""
from v20natri import *
from mpmath import mp
from scipy.integrate import quad
import math
def ratvalue(w,u):
    def p(v):return mp.polyval([mp.mpf(str(x))for x in v.coeffs()][::-1],u)
    return p(w.u)/p(w.v)
def direct(bp,y,s):
    x=1-y;z=1-s;L=x*y;M=L/z
    h=1+bp;t=z/s
    p,d=gtree();vals=defaultdict(lambda:mp.zero)
    for e,c in p.terms():
        i,j,k,a,d=map(int,e[2:7]);q=int(e[10])
        vals[j-1,k-1]+=mp.mpf(str(c))*(-bp)**q*L**i*(x*t)**j*(y*t)**k*(s*x)**a*(s*y)**d
    # Keep original dimensions and momenta until after constructing the current.
    common=L*z**(1+2*bp)/(8*h*s*z*s**2*t**4*L**3)
    top=mp.fsum(q for (m,n),q in vals.items()if m+n==2)
    nxt=mp.fsum(q for (m,n),q in vals.items()if m+n==1)
    nxt+=mp.fsum(q*(m*y*y+n*x*x+(m*(m-1)*y*y+n*(n-1)*x*x-2*m*n*x*y)/h-2*M)
                      for (m,n),q in vals.items()if m+n==2)
    p0=bp+mp.mpf('.5')
    def at(rho):
        r=mp.sqrt(rho);a=rho+y*y;c=rho+x*x;b0=2*y*r;c0=-2*x*r
        def inverse(k,j):
            q=4*r*k/(r+k)**2
            return mp.hyp2f1(1,p0,2*p0+j,q)*mp.rf(p0,j)/mp.rf(2*p0,j)/(r+k)**2
        inv={}
        for l,z0 in [(y,1),(x,-1)]:
            J=[inverse(l,j)for j in range(3)]
            inv[z0]=[J[0],z0*(2*J[1]-J[0]),4*J[2]-4*J[1]+J[0]]
        def mean(m,n):
            if m==n==-1:return (x*inv[-1][0]+y*inv[1][0])/(rho+L)
            if m==-1:return sum(comb(n,j)*c**(n-j)*c0**j*inv[1][j]for j in range(n+1))
            if n==-1:return sum(comb(m,j)*a**(m-j)*b0**j*inv[-1][j]for j in range(m+1))
            return sum(comb(m,j)*comb(n,k)*a**(m-j)*b0**j*c**(n-k)*c0**k*
                       mp.rf(mp.mpf('.5'),(j+k)//2)/mp.rf(h,(j+k)//2)
                       for j in range(m+1)for k in range(n+1)if (j+k)%2==0)
        return mp.fsum(q*mean(m,n)for (m,n),q in vals.items())/(rho+M)**2
    def integrate(g,walls):
        return mp.fsum(quad(lambda z:float(g(mp.mpf(z))),float(a),float(b0),epsabs=1e-10,epsrel=2e-10,limit=120)[0]
                       for a,b0 in zip(walls,walls[1:])if b0>a)
    lo=integrate(lambda r:at(r)*r**bp,sorted([0,x*x,y*y,1]))
    hi=integrate(lambda r:(at(1/r)-top-r*nxt)*r**(-2-bp),[0,1])
    return common*(lo+hi-top/h-nxt/bp)
def reduced(bp,y,s0):
    z=1-s0;x=1-y;W=1-s0*y
    G=mp.gamma(1+bp)*mp.gamma(1-bp)
    nums=((x*y*z)**bp,bp*W**(2*bp)*mp.betainc(bp,bp,0,y*z/W),bp*z**(2*bp)*mp.betainc(bp,bp,0,y))
    V=(s0,z,y,x,W)
    return G*mp.fsum(ratvalue(r,bp)*prod(p**k for p,k in zip(V,pw))*nums[g]for (pw,g),r in compact0(raw()).items())
def compare(bp,y,s0):
    with mp.workdps(36):
        bp,y,s0=map(mp.mpf,map(str,(bp,y,s0)))
        a=direct(bp,y,s0)
        b=(reduced(bp,y,s0)+reduced(bp,1-y,s0))/2
        return dict(b=float(bp),y=float(y),s=float(s0),direct=float(a),reduced=float(b),error=float(abs(a-b)/(1+abs(b))))
def checkY(bp,s0):
    with mp.workdps(32):
        G=mp.gamma(1+bp)*mp.gamma(1-bp)*mp.beta(bp,bp)
        z=1-s0
        ref=G*mp.fsum(mp.mpf(str(v.subs(B,s.Rational(str(bp))).evalf(30)))*s0**(m-1)*z**(n-1+k*bp)
                     for (m,n,k),v in reduceY().items())
        est=quad(lambda y:float(reduced(mp.mpf(bp),mp.mpf(y),mp.mpf(s0))),0,1,epsrel=1.e-10,limit=100)[0]
        return dict(b=bp,s=s0,direct=est,reduced=float(ref),error=float(abs(est-ref)/(1+abs(ref))))
def main():
    out=[]
    for par in [(.23,.31,.43),(.37,.57,.19),(.13,.22,.72)]:
        a=compare(*par);print(a,flush=True);out.append(a)
    y=[checkY(.24,.38),checkY(.37,.72)]
    print(y,flush=True)
    (root/'results/v20natri_check.json').write_text(json.dumps(dict(angular=out,energy=y),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()

