"""Exact C-parameter and higher polynomial moments, by analytic Mellin continuation."""
from functools import lru_cache
from pathlib import Path
import json
import sympy as s
from longps import DATA,ROOT

eps=s.Symbol('eps')
z2,z3,z4,z5=map(s.zeta,(2,3,4,5))
@lru_cache(None)
def simple(t,kind):
    # Laurent polynomial in eps of M_(t+eps), through its linear term.
    u=t+eps
    h=z2*eps-z3*eps**2+z4*eps**3-z5*eps**4
    if t<0:
        h+=-1/eps+sum(s.harmonic(-t-1,i+1)*eps**i for i in range(5))
    else:
        h+=sum(s.harmonic(t,i+1)*(-eps)**i for i in range(5))
    h2=z2-h.diff(eps)
    inv=1/eps if t==0 else sum((-eps)**i/s.Integer(t)**(i+1) for i in range(4))
    if kind=='one':f=inv
    elif kind=='y':f=-h*inv
    elif kind=='yy':f=(h*h+h2)*inv
    elif kind=='U':f=(z2-h*inv)*inv
    elif kind=='V':
        assert t>=1
        f=(z3-(z2-h*inv)*inv)*inv
    else:raise ValueError(kind)
    f=f.expand()
    return sum(f.coeff(eps,i)*eps**i for i in range(-3,2))

def term(t,ex):
    j,k,h,a,b,c,d=ex
    pref=z2**h*z3**a
    kind='y'*k+'U'*b+'V'*c+'B'*d
    if kind=='B':
        assert t>=1 and j==0
        return pref*sum((-1)**i*s.binomial(t-1,i)*term(i+1,(0,0,0,0,0,1,0)) for i in range(t))
    if kind=='yU':
        assert t>=1 and j==0
        return pref*(-sum(simple(i,'U').coeff(eps,0) for i in range(1,t+1))
                   +simple(t,'yy').coeff(eps,0)-2*z3)/t
    assert j<=1
    f=simple(t,kind or 'one')
    return pref*(f.diff(eps) if j else f)

def moment(name,k=0):
    ans=0
    for ex,num,D,a,b in DATA[name]['poly']:
        assert b in (0,1)
        for n,h in enumerate(reversed(num)):
            if h==0:continue
            t=2+k-a+n
            part=term(t,ex)
            if b==0:part-=term(t+1,ex)
            ans+=6*s.Rational(h,D)*part
    ans=ans.expand()
    assert all(ans.coeff(eps,j)==0 for j in (-3,-2,-1))
    return ans.coeff(eps,0)

def main():
    report={'weight':'6*z^(1+k)*(1-z), Born-normalized and color stripped, no delta(u) constant.'}
    for name in ['A_Pg','L_PS']:
        rows=[]
        for k in range(4):
            value=moment(name,k)
            print(name,k,value,value.evalf(32),flush=True)
            rows.append(dict(k=k,exact=str(value),decimal=str(value.evalf(45))))
        report[name]=rows
    (ROOT/'results/longps_moment.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
