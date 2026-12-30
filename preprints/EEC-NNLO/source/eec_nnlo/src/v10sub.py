"""Closed Laurent form of the subtracted triple collinear kernel."""
from v10exact import *
from v10forest import cfg
def pol(q):
    a=s.Poly(q,b)
    return sum(v*b**j for (j,),v in a.terms() if j<=4).expand().subs(Z**2,5*T/2)
def geom(j):
    return sum((-s.Rational(2,j)*b)**l/j for l in range(5))
def run():
    omega=pol((1-2*Z*b*b+8*V*b**3/3+T*b**4)*geom(1))
    B=pol(omega*pol(gamma(1)**2))
    c=pol(omega*B)
    h=1+b
    P=1+2*b
    L=pol(2*P*P*(1-Z*b**2+5*V*b**3-31*T*b**4/2)+P*b*(h*geom(3)-4))
    K=pol(2*h*P*b*geom(3))
    G=1+Z*b*b+7*T*b**4/4
    v=json.loads((root/'results/v10exact.json').read_text())['kernels']
    f=json.loads((root/'results/v10forest.json').read_text())
    out={}
    for k,(ty,C,D,i,g,r) in cfg.items():
        ds=pol(c*(i*8*P*P+g*L+2*r*K)/4)
        a0=4*(P*B-1)
        d,j={'q':(a0+b*B*(b-3),b-3),'g':(a0+b*B*(-4+h*geom(3)),-s.Rational(11,3)),
              'f':(b*B*(2-2*geom(3)),2-s.Rational(2,3)*sum((-b)**l for l in range(4))),'0':(0,0)}[ty]
        us=pol(pol(omega*P)*pol(C*d+D*G*j*b/2)/2)
        full=sum(s.sympify(q)*(-b)**l for l,q in enumerate(v[k]['exact']))
        rem=pol(full-ds-us)
        assert rem.coeff(b,0)==rem.coeff(b,1)==0
        out[k]={}
        for tag,y in [('ds',ds),('single',us),('remainder',rem)]:
            t=[(-1)**l*y.coeff(b,l) for l in range(5)]
            diff=max(abs(num(q)-w) for q,w in zip(t,f[k][tag]))
            assert diff<1.e-10,(k,tag,diff)
            out[k][tag]=list(map(str,t))
        print(k,out[k]['remainder'],flush=True)
    return out
if __name__=='__main__':(root/'results/v10sub.json').write_text(json.dumps(run(),indent=1)+'\n')
