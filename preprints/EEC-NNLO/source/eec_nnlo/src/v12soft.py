"""Closed spectator sphere and dq/q primitive of the isolated A40 soft subtraction."""
from v12a import soft,mp,json,ROOT
def pieces(s):
    l=1-s
    return l,(-2*s*l/(1+s),-mp.log(s),2,l),(4*(1+s*s)/(l*(1+s)),-mp.log(s),-2,-l/s)
def sphere(s,q):
    a=q/(1+q);l,*p=pieces(s)
    def M(x):
        return 1-6*x*x+(2+8/l)*x-4/l+sum(c*(d+e*mp.log1p(-t*x))/(l*(1-t*x)) for c,d,e,t in p)
    return 2*l*((1-a)*M(a)-M(0))
def primitive(s,Q):
    a=Q/(1+Q);l,*p=pieces(s)
    m=1-4/l+sum(c*d/l for c,d,e,t in p)
    f=(2+8/l)*a-3*a*a+m*mp.log1p(-a)
    for c,d,e,t in p:
        g=mp.log1p(-t*a)
        f-=c/l*(d*g+e*(mp.polylog(2,t*a)+g*g/2))
    return 2*l*f
def verify():
    mp.mp.dps=38
    rows=[]
    for x,y in [('.02','.07'),('.31','1'),('.81','.54'),('.99','1')]:
        s=mp.mpf(x);q=mp.mpf(y);a=q/(1+q)
        test=mp.quad(lambda r:sphere(s,r)/r,[0,q])
        def at(v):
            U=lambda y:2*(1-s)*(1-y)*(s*s+((1-s)*y)**2+2*(1-s)*(1-y))/((1-(1-s)*y)*(1-s)*(s+(1-s)*y))
            return 2*(1-s)*((v*U(v)-a*U(a))/((1+q)*abs(v-a))-U(v))
        integ=mp.quad(at,[0,a,1],method='gauss-legendre')
        phi=max(abs(mp.quad(lambda w:soft(s,q,v,w),[0,mp.pi])/mp.pi-at(v))for v in (a/2,(1+a)/2))
        errors=[abs(test-primitive(s,q)),abs(integ-sphere(s,q)),phi]
        assert max(errors)<mp.mpf('1e-27'),errors
        rows.append(dict(S=x,Q=y,sphere=str(sphere(s,q)),primitive=str(test),errors=list(map(str,errors))))
    return rows
def closed():
    import sympy as s
    l,z,w=s.symbols('log2 zeta2 zeta3')
    a=(z-l*l)/2
    c=7*w/8-z*l/2+l**3/6
    P=l*(-a-l*l/2)-(w-c-l*z+l**3/2)+l**3/3-z*l+w/2
    Q=-3*z*l/2+5*w/8+w/4-2*w
    E=36*(l/2-(1-l)/2)-8*(3*l/8-(s.Rational(3,16)-l/8))
    M=-14*a-20*l+1+l+16*z
    N=-7*l*l-12*(1-l)+s.Rational(3,2)-l+6*z
    ans=s.expand(s.Rational(33,4)+7*l+8*(P+Q)+E+M+N-28*w+16)
    return ans,ans.subs({l:s.log(2),z:s.zeta(2),w:s.zeta(3)}).evalf(36)

if __name__=='__main__':
    out=verify()
    with mp.workdps(35):
        r=mp.quad(lambda t:primitive(t,mp.mpf(1)),[0,.1,.5,.9,1])
    exact,val=closed()
    assert abs(mp.mpf(str(val))-r)<mp.mpf("1e-29")
    print(exact,r)
    (ROOT/'results/v12soft.json').write_text(json.dumps(dict(exact=str(exact),checks=out,integral_dS_Q1=str(r),note='Isolated Jstar only. No upstream splitting factor or other antennae.'),indent=1)+'\n')

