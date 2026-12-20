"""Exact Mellin moments of the double-primary part, including the C-parameter."""
import json
import functools
import sympy as s
from ibp_pp import OUT
d,z=s.symbols('delta z')
Z=s.zeta


@functools.lru_cache(None)
def moments(n):
    invq=1/d if n==0 else sum((-d)**k/s.Integer(n)**(k+1) for k in range(6))
    # h(q)=psi(1+q)+gamma, Laurent around integer n via shift.
    h=sum((-1)**(i+1)*Z(i+1)*d**i for i in range(1,7))
    if n>=0:
        h+=sum((-d)**j*s.harmonic(n,j+1) for j in range(5))
    else:
        h+=-1/d+sum(d**j*s.harmonic(-n-1,j+1) for j in range(5))
    h=h.expand()
    k=Z(2)-h.diff(d)
    r=-2*Z(3)-h.diff(d,2)
    L=-h*invq
    LL=(h**2+k)*invq
    LLL=(-h**3-3*h*k+r)*invq
    P=Z(2)*invq+L*invq
    D={'1':1*invq,'lt':L,'lt**2':LL,'lt**3':LLL,'lt**2*lz':LL.diff(d),
        'lt*zeta2':L*Z(2),'L2z':P,'L3z':Z(3)*invq-P*invq,
        'zeta2':Z(2)*invq,'zeta3':Z(3)*invq}
    if n>=1:
        U=Z(3)-sum((Z(2)-s.harmonic(j,2))/j for j in range(1,n+1))
        Y=(h**2+k).diff(d).subs(d,0)/2
        D['L3t']=U/n
        D['L2z*lt']=Z(2)*L.subs(d,0)-LL.diff(d).subs(d,0)-(U-Y)/n
    else:
        U=Z(3)-d*Z(2)**2/2
        if n<0:
            U+=Z(2)/d-2*Z(3)
            for j in range(1,-n):
                U-=(1/d**2 + Z(2)+s.harmonic(j-1,2))*(1+d/j+d**2/j**2)/j
        D['L3t']=U*invq
    return D


@functools.lru_cache(None)
def laurent(n,word):
    expanded=moments(n)[word].expand()
    return sum(expanded.coeff(d,j)*d**j for j in range(-5,1))


def moment(key, power=0):
    data=json.loads((OUT/'ibp_pp.json').read_text())[key]
    total=s.Integer(0)
    for word,coeff in data.items():
        terms=s.cancel(6*z**(power+1)*(1-z)*s.sympify(coeff)).expand().as_ordered_terms()
        for term in terms:
            c,p=term.as_coeff_exponent(z)
            assert c.is_Rational and p.is_Integer
            total+=c*laurent(int(p)+1,word)
    ans=s.expand(total)
    assert not ans.has(d),ans
    return ans

if __name__=='__main__':
    obj={}
    for key in ['Q0','Q1','Q2','B_pp','C_pp']:
        for k in [0,1,2]:
            m=moment(key,k)
            obj[f'6z^(1+{k})(1-z)*{key}']={'exact':str(m),'value':str(m.evalf(48))}
            print(key,k,m,m.evalf(36),flush=True)
    (OUT/'ibp_moments.json').write_text(json.dumps(obj,indent=2)+'\n')
