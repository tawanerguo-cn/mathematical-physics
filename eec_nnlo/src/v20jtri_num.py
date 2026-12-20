"""Independent Feynman integrals for both angle poles and for the moving energy pole."""
import math,json
from scipy.integrate import quad
from scipy.special import gamma,hyp2f1
from v20jtri_move import wm,wfactor,angles,one,results

def value(v,b):
    return sum(float(c)*b**k for k,c in enumerate(v.coeffs()))

def wcheck(x,y,v,b):
    z=v*y
    q=1-z
    T=hyp2f1(8*b,1,1+6*b,q)/6
    def integrate(f):
        return quad(f,0.,1.,epsabs=2.e-14,epsrel=2.e-13,limit=200)[0]
    errs=[]
    for channel in (0,6,7):
        A={0:0,6:1-v*(1-x),7:1-v}[channel]
        R=-4*b*A*z**(-2*b)*integrate(lambda t:t**(6*b)*(1-q*t)**(2*b)/(1-A*t))
        for m in range(0 if channel else -2,4):
            def raw(t):
                S=z+q*t
                ext=1 if not channel else t/(S-A*t)
                return b*t**(3+6*b-m)*S**(-5-8*b)*ext
            exact=integrate(raw)
            if channel:
                got=z**(-1-m)*sum((1,T,R)[j]*q**i*A**l*value(c,b)for (j,i,l),c in wm(m).items())
            else:
                got=sum((1,T)[j]*z**i*q**l*value(c,b)for (j,i,l),c in wfactor(m).items())
            errs.append(abs(exact-got)/(1+abs(exact)))
    return max(errs)

def anglecheck(x,y,b):
    r=1-x-y
    q=x+y
    L=r*q
    N=gamma(1+b)*gamma(1-2*b)/gamma(1-b)/b
    def direct(m):
        # u = Feynman parameter of E + parameter of F * y/(x+y).
        # Integrating the parameter of F first gives a continued Gauss integral.
        ans=0
        for c in (x/q,y/q):
            def f(t):
                C=c*(1-c*t)
                return c*C**(2*b-1-m)*hyp2f1(m+1-2*b,m-b,m+1-b,-x*y/(L*C))
            ans+=quad(f,0.,1.,weight='alg',wvar=(b-1,0.),epsabs=1.e-13,epsrel=1.e-13)[0]
        return ans*L**(b-m)*gamma(1+b)*gamma(m+1-2*b)/gamma(m+1-b)/N
    def leg(x,y):
        C=y*(1-y)/L
        return L**b*C**(2*b)*hyp2f1(1-2*b,b,1+b,y*r/(q*(1-y)))
    M=(L**b*(x*y/(r*q*q))**(2*b),leg(x,y),leg(y,x),direct(0))
    errs=[]
    for m in (1,2):
        a=angles({(1,0,0,0,0,0,0,-1,-1,m):one})
        got=sum(value(c,b)*M[i]*math.prod(t**j for t,j in zip([x,y,r,1-x,1-y,q],key))for (_,i,key),c in a.items())
        errs.append(abs(got/direct(m)-1))
    return max(errs)

def compare():
    points=[]
    for x,y,v,b in ((.27,.31,.46,.003),(.17,.58,.65,.005),(.42,.19,.57,.006)):
        points.append(dict(x=x,y=y,v=v,b=b,angle_max_relative=anglecheck(x,y,b),w_max_scaled=wcheck(x,y,v,b)))
    return points
if __name__=='__main__':
    d=compare()
    print(d)
    assert max(max(t['angle_max_relative'],t['w_max_scaled'])for t in d)<1.e-9
    (results/'v20jtri_num.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
