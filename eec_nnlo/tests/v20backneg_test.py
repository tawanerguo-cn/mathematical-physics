"""Analytic and numerical checks for the two universal Euler systems."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backneg_euler import *
from mpmath import mp
from v20input import results
import json
def rat(r,b):
    get=lambda p:mp.polyval([mp.mpf(str(q)) for q in p.coeffs()[::-1]],b)
    return get(r.u)/get(r.v)
def direct(t,i,j,k,b,z):
    A,B,C=((0,1,0),(1,0,1))[t]
    a=1+i+A*b;d=1+j+B*b
    return mp.beta(a,d)*mp.hyp2f1(-k-C*b,a,a+d,z,zeroprec=240)
def compare():
    count=0;err=mp.zero
    for b,z in [(mp.mpf(2)/13,mp.mpf(4)/11),(mp.mpf(1)/9,mp.mpf(7)/9)]:
        for t in range(2):
            J=mp.one if not t else b*direct(1,-1,0,0,b,z)
            K=b*z*direct(t,0,0,-1,b,z)
            for x,y,k in product((-4,-2,-1,0,1,2,5),range(4),(-5,-3,-1,0,1,3)):
                i,j=(x,y)if t else(y,x)
                v=direct(t,i,j,k,b,z)
                r=mp.fsum(rat(q,b)*z**m*(1-z)**n*(J,K)[s]for (s,m,n),q in euler(t,i,j,k).items())
                err=max(err,abs(r-v)/(1+abs(v)))
                count+=1
    assert err<mp.mpf('1e-47'),err
    return count,mp.nstr(err,8)
def beta_identity():
    # J_1(z)-K_1(z)=(1-z)^b and J_0(z)=1.
    cnt=0
    for p in product((-4,-1,1,3),(-5,-2,-1,0,2)):
        for r in ((-1,-1,1,1),(0,-1,1,1),(-1,0,1,1),(-1,-2,1,2),(-2,-1,2,1)):
            x,y,c,d=r
            s=(x,y-1,c,d)
            a=expanded(0,0,p,r,4)
            j=expanded(1,0,p,s,4)
            k=expanded(1,1,p,s,4)
            diff={m:sy.expand(a.get(m,0)-j.get(m,0)+k.get(m,0))for m in set(a)|set(j)|set(k)}
            assert not any(diff.values()),(p,r,diff)
            cnt+=1
    return cnt
def signs():
    # Beta(eta,1+D eta) exact through b^3 including non-positive integer shifts.
    e=sy.Symbol('eta')
    g=sy.exp(sum((-1)**n*sy.zeta(n)*(1+2**n-3**n)*e**n/n for n in range(2,5)))
    count=0
    for t in (-4,-3,-2,-1):
        x=1/e
        for k in range(t+1,0):x*=(1+3*e+k)/(e+k)
        rhs=sy.series(x*g,e,0,4).removeO().expand()
        v=expanded(0,0,(t,0),(0,0,1,2),4)
        assert sy.expand(v.get((0,0),0)-rhs.coeff(e,0))==0
        assert sy.expand(v.get((-1,-1),0)-rhs.coeff(e,-1))==0
        assert sy.expand(v.get((1,1),0)-rhs.coeff(e,1))==0
        assert not any(q for (j,k),q in v.items()if (j,k)not in ((0,0),(-1,-1),(1,1)))
        count+=1
    return count
def beta_pair():
    # Shifted Gamma expansion versus independent endpoint solution for J0.
    from v20backneg_plus import regular,ZETA
    def collect(g,offset=0):
        d=defaultdict(lambda:sy.S.Zero)
        for pole,p,j,s in regular(g,4+offset):
            p+=offset
            for i,v in enumerate(s.coeffs()):
                if i+p<=1 and v:d[-pole,i+p]+=sy.Rational(str(v))*ZETA[j]
        return d
    base=((1,-1,0,1),)
    norm=collect(base,1)
    count=0
    for i,j in ((-5,-4),(-1,-1),(0,-3),(1,0),(3,-2)):
        for a,b,c,d in ((-1,-1,1,1),(0,-2,1,2),(-1,0,2,1),(-1,1,1,2),(0,0,1,2)):
            g=base+((i+1,a,c,1),(j+1,b,d,1),(i+j+2,a+b,c+d,-1))
            v=collect(g)
            for (q,r),m in expanded(0,0,(i,j),(a,b,c,d),4).items():
                for (h,t),n in norm.items():v[q+h,r+t]-=m*n
            bad={k:sy.expand(y)for k,y in v.items()if k[1]<=0 and sy.expand(y)}
            assert not bad,(i,j,a,b,c,d,bad)
            count+=1
    return count
def run():
    with mp.workdps(65):count,err=compare()
    a=beta_identity()
    n=signs()
    d=dict(gauss_moments=count,abs_over_1_plus_ref=err,beta_identity=a,endpoint_derivatives=n,
           gamma_Euler_agreement=beta_pair(),b_top_moment=4,q_powers=[-1,0,1])
    print(d,flush=True)
    (results/'v20backneg_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

