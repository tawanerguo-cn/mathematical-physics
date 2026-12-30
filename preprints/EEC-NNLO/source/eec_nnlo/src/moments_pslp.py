"""Leading-power all-nu primary-secondary Mellin generator."""
import sympy as s
from moments_contact import nu, ROOT
h,d=s.symbols('h d')
K,D,P,J=s.symbols('K D P J')
def generate():
    y=1-h; x=2*h-1
    A=(1-d)/h
    t=1-A
    r=t*h/d;W=t/d
    pref=s.Rational(3,2)*t**3*A*h/d**3
    p=2*A*(1-2*r+2*r*r)+4*t/A+4*r*nu-2*A*h*nu+4*r*W/A*(-2*y+nu*(2*y-x))
    q=(4*r+2*A*h)*y+4*r*W/A*(-x*y+2*nu*h*y/(1-nu))
    coeff=[s.cancel(s.together(pref*b)) for b in (p,q)]
    I={0:J,1:P/h}
    for m in range(1,5):
        I[m+1]=s.cancel((((h-2)*(1-m)+nu*(2*h-3))*I[m]+(2+3*nu-m)*I[m-1])/(m*y))
    for m in range(1,4):
        I[-m]=J*sum(s.binomial(m,j)*(-h)**j*s.rf(1+2*nu,j)/s.rf(2+3*nu,j) for j in range(m+1))
    out=[]
    for c in coeff:
        p0,q0=s.fraction(c)
        k=s.Poly(q0,d).degree()
        q0=s.Poly(q0,d).LC()
        pol=sum(g*I[k-m] for (m,),g in s.Poly(p0,d).terms())
        out.extend([s.factor(s.cancel(s.together(pol.diff(b)/q0))) for b in (J,P)])
    return out
if __name__=='__main__':
    import json
    u=generate()
    for x in u:print(x,flush=True)
    (ROOT/'data/moments_pslp.json').write_text(json.dumps(list(map(str,u)),indent=2))
