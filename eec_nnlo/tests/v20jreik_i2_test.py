"""Direct radial/angular quadrature and an exact audit of the three original pinch inputs."""
from math import sqrt
from scipy.special import hyp2f1,beta,gamma
from scipy.integrate import quad
from v20jreik_i2_run import LIST,ratios,tag,load,write,s

def angular(b,j,x,y,a):
    C=1+a
    h=1+b
    p=b*(1-3*int(j==2))
    def integrand(t,inv):
        T=sqrt(t)
        A=(C*t+1/x if inv else C+t/x)+(1+t)/y
        B=2*T/y
        if j!=1:
            return A**(b-1)*hyp2f1((1-b)/2,(2-b)/2,h,(B/A)**2)
        def f(u):
            K=(1-T)**2+4*T*u
            return K**(-3*b)*(A-B+2*B*u)**(b-1)
        alpha=h-1.5
        return quad(f,0,1,weight='alg',wvar=(alpha,alpha),epsabs=1e-11,epsrel=1e-11,limit=200)[0]/beta(alpha+1,alpha+1)
    total=0
    for i,k in ((False,p-1),(True,b if j else -2*b)):
        # Depending on j the split at t=1 can have a nonanalytic integrable
        # cusp. Integrating in two charts keeps both infinite tails separate.
        total+=quad(lambda u:integrand(u**(1/(1+k)),i),0,1,epsabs=1e-11,epsrel=1e-11,limit=200)[0]/(1+k)
    return x*gamma(1-b)*total/gamma(h)

def closed(b,j,x,y,a):
    D=1+(1+a)*(x+y)
    L=1+(1+a)*y
    if j==0:
        z=x/((x+y)*L)
        val=D**(2*b)*(x+y)**(-3*b)*hyp2f1(1,3*b,1+b,z)/L
    if j==1:
        z=-(1+a)**2*x*y/D
        val=y**(-3*b)*D**(-b)*L**(3*b-1)*hyp2f1(b,3*b,1+b,z)
    if j==2:
        val=-.5*x**(-3*b)*D**(2*b)*L**(-1-3*b)
    return (x*y)**(1+b)*gamma(1-2*b)*val/b

def test_gaussian():
    checks=[]
    for j in range(3):
        b=-.125 if j==2 else .125
        for x,y,a in ((.63,1.25,.55),(1.7,.75,1.13)):
            params=b,j,x,y,a
            lhs=angular(*params);rhs=closed(*params)
            checks.append(dict(det=j,b=b,X=x,Y=y,a=a,integral=lhs,gaussian=rhs,relative=abs(lhs/rhs-1)))
    assert max(r['relative'] for r in checks)<1e-9
    return checks

def test_tables():
    z=load('v20jreik_i2.json')
    g=load('v20jpent_auditi2.json')
    m=load('v20jreik_i2_compare.json')
    for E,lead in zip(LIST,[s.Rational(3,4),0,s.Rational(-5,24)]):
        h=tag(E)
        for c,q in ratios(E).items():
            name=c+'_'+h
            assert s.sympify(m[name]['new']['-4'])==q*lead
            old=load('v20jpent_'+name+'_cut2all.json')
            for k in map(str,range(-6,2)):
                X=sum(s.sympify(t[k])for t in z[h][c].values())
                Y=sum(s.sympify(t[k])for t in g[h].values())
                Z=s.sympify(m[name]['new'][k])
                assert not s.expand(Z-X-q*Y)
                assert not s.expand(Z-s.sympify(old[k])-s.sympify(m[name]['delta'][k]))

if __name__=='__main__':
    test_tables()
    checks=test_gaussian()
    write('v20jreik_i2_checks.json',checks)
    print('Exact color and comparison tables OK. Maximum transverse quadrature error',max(v['relative']for v in checks))

