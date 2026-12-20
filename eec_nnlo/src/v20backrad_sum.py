"""Convolve the diagonal ordered-gap moments at fixed total transverse momentum."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20input import results,colors
import sympy as s
import json
b=s.symbols('b')
def conv(i,j):
    # shift (k2^2)^i (p^2)^j in the outer propagator, normalized by the unit denominator
    h=1+b
    a=1;d=2-h
    return s.factor(s.rf(h-a,i)*s.rf(h-d,j)*s.rf(a+d-h,-i-j)/
                    (s.rf(a,-i)*s.rf(d,-j)*s.rf(2*h-a-d,i+j))) if i<1 else s.S.Zero
def tensor():
    x,y=s.symbols('x y')
    integrand=s.expand((b*(1-x-y)**2/2+x*y)/(1+2*b))
    return s.factor(sum(c*conv(i-1,j)for (i,j),c in s.Poly(integrand,x,y).terms()))
def data():
    T=json.loads((results/'v20backrad_q.json').read_text(encoding='utf8'))
    D=tensor()
    print('double tensor',D)
    G={k:[0]*7 for k in (2,3)}
    for k in (2,3):
        for c,l,p,q in T[str(k)]:
            x=p[:3];g=p[3:]
            if max(x)>=0:continue
            if k==3:
                assert p==[-1,-1,-1,0,0,0]
                v=1
            elif p==[-1,-2,-1,1,0,1]:v=D
            else:
                assert x==[-1]*3 and sum(g)==1
                v=s.Rational(1,3)
            G[k][c]+=s.Rational(q)*b**l*v
    out={'double_tensor':str(D),'coefficients':{}}
    for c in range(7):
        lp=s.factor(-G[3][c]/(4*(1+b)))
        np=s.factor(-G[2][c]/(4*(1+b)))
        y=s.factor(np+(2+3*b)*lp)
        print(colors[c],lp,np,y,'; b^-2,b^-1 =',y.subs(b,0),s.diff(y,b).subs(b,0))
        out['coefficients'][colors[c]]=dict(lp=str(lp),raw_nlp=str(np),nlp=str(y),
              b_m2=str(y.subs(b,0)),b_m1=str(s.diff(y,b).subs(b,0)))
    return out
if __name__=='__main__':
    (results/'v20backrad.json').write_text(json.dumps(data(),indent=1)+'\n',encoding='utf8')

