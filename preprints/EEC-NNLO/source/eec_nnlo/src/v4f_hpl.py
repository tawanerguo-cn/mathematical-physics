"""Exact HPL construction for bare PP. See derivations/v4f.md for the two-master DE."""
from __future__ import annotations
from functools import lru_cache
from pathlib import Path
import sympy as s
import json
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'/'v4f_pp_hpl.json'
e,z,t,Z2,Z3=s.symbols('e z t Z2 Z3')
def H(word):return s.Symbol('H'+word) if word else s.Integer(1)
def terms(expr):
    words=sorted([u for u in expr.free_symbols if u.name.startswith('H')],key=str)
    v=s.expand(expr)
    for h in words:
        a=v.coeff(h)
        v-=s.expand(a*h)
        yield h.name[1:],a
    if v:yield '',v
def diff(expr):
    val=s.diff(expr,z)-s.diff(expr,t)
    for w,p in terms(expr):
        if w:val+=p*H(w[1:])/(z if w[0]=='0' else t)
    return s.expand(val)
@lru_cache(None)
def taylor(w,n):
    if not w:return s.Integer(n==0)
    if n<=0:return s.Integer(0)
    return (taylor(w[1:],n) if w[0]=='0' else sum(taylor(w[1:],k) for k in range(n)))/s.Integer(n)
@lru_cache(None)
def integ(w,n):
    # primitive of z^n H_w with zero constant term in its Laurent expansion at zero
    if n==-1:
        return H('0'+w)
    ret=(z**(n+1)*H(w)-taylor(w,-1-n))/s.Integer(n+1)
    if w:
        if w[0]=='0':a=integ(w[1:],n)
        else:
            a=H('1'+w[1:])
            if n+1<0:a+=sum(integ(w[1:],i) for i in range(n+1,0))
            else:a-=sum(integ(w[1:],i) for i in range(n+1))
        ret-=a/(n+1)
    return ret
def primitive(expr):
    val=0
    for w,p in terms(expr):
        r=s.cancel(p.subs(t,1-z))
        u=s.cancel((1-z)*r).subs(z,1)
        val+=u*H('1'+w)
        q=s.expand(s.cancel(r-u/(1-z)))
        for term in s.Add.make_args(q):
            n=int(term.as_powers_dict().get(z,0))
            scalar=s.cancel(term*z**(-n))
            assert z not in scalar.free_symbols
            if scalar:val+=scalar*integ(w,n)
    return s.expand(val)
def row(k,order=2,seedinput=None):
    if order not in (2,3):raise ValueError(order)
    Z4=s.Symbol('Z4')
    def cut(expr):
        v=s.expand(expr)
        return sum(v.coeff(e,j)*e**j for j in range(order+1))
    def inv(a):
        v=a.subs(e,0)
        return sum((v-a)**j/v**(j+1) for j in range(order+1))
    b=4-2*e;r=2+k;c=4-r*e;h=1-e
    T=1+e**2*(r**2*H('01')-2*r*Z2)
    V=H('1')+e*((r+2)*H('01')+(2-r)*H('11'))+e**2*(
          (r+2)**2*H('001')+(4-r*r)*H('011')+4*H('101')+(2-r)**2*H('111')-2*r*Z2*H('1'))
    if order==3:
        t3=-2*r*(r+2)*Z3+r*r*((r+2)*H('001')+(2-r)*H('011'))
        T+=e**3*t3
        v3=sum(p*H('1'+w) for w,p in terms(t3))
        v3+=sum(p*((r+2)*H('0'+w)+(2-r)*H('1'+w)) for w,p in terms(s.expand(V).coeff(e,2)))
        V+=e**3*v3
    I={0:cut(inv(1-2*e)*(T+r*e*t*V/z)),1:V/z}
    for j in [1,2,3]:
        I[j+1]=cut(inv(j-r*e)*(((1-j)*z+2*(j-1)+(2-r)*e)*I[j]+(2-j-2*e)*I[j-1])/t)
    for j in [0,-1]:
        I[j-1]=cut(inv(2-j-2*e)*((j-r*e)*t*I[j+1]-((1-j)*z+2*(j-1)+(2-r)*e)*I[j]))
    def moment(A,B,C):
        w=s.Symbol('w')
        return s.expand(sum(r0*I[C-i] for (i,),r0 in s.Poly((1-w)**A*(w-t)**B,w).terms())/z**(A+B))
    R=cut((c-1)*inv(c-2)*moment(2,2,2)/t)
    Mplus=cut(diff(R)*inv(c-1))
    M=R+z*Mplus
    # M_(c-1) from the transformed 3F2 at unity
    r0=s.Rational(245,12)-12*Z2
    r1=s.Rational(815,16)-22*Z2-12*Z3
    r2=-s.Rational(1175,48)+41*Z2-36*Z3
    beta=cut((1-r**2*e**2*Z2-2*r**3*e**3*Z3)*(c-2)*(c-3)**2*inv(2*c-6)*inv(2*c-7)*inv(2*c-5)*inv(2*c-4))
    seed=cut(beta*(1-k*e*(r0+e*(2*r1+r*r2))))
    if order==3:
        assert seedinput is not None and len(seedinput)==4
        seed=cut(beta*sum(v*e**j for j,v in enumerate(seedinput)))
    Mminus=seed+z*(M+R)+(c-2)*primitive(R)
    V=h/t*(moment(1,3,4)-2*z*moment(2,3,4)+z*z*moment(3,3,4))+2*z*moment(2,3,4)
    W=h*t*((2-c)*M+(b-1)*Mplus+(c-1)*moment(3,2,4))
    U=2*(z*z/t-e)*(Mminus-M)+2*(z+e*z-z*z/t)*(M-Mplus)
    # Gamma prefactor without z,t exponent
    pref=cut((1+2*e+(4-2*Z2)*e**2+(8-4*Z2-8*Z3/3)*e**3)*h*inv(2*h+1)*(1-2*k*Z2*e**2-2*k*r*Z3*e**3))
    for j in (1,2,3):pref=cut(pref*(j-2*e)*inv(j-r*e))
    val=cut(pref*cut(V+W+U))
    rows=[]
    for j in range(order+1):
        row={}
        for w,p in terms(val.coeff(e,j)):
            for (i,l,m),q in s.Poly(p.subs(Z2**2,5*Z4/2),Z2,Z3,Z4).terms():
                coeff=s.factor(s.cancel(q.subs(t,1-z)))
                if coeff:row[f'{w},{i},{l}'+(f',{m}' if order==3 else '')]=str(coeff)
        rows.append(row)
    return rows
def generate():
    obj={str(i):row(i) for i in (1,2)}
    OUT.write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':generate()

@lru_cache(1)
def table():
    obj=json.loads(OUT.read_text())
    return {int(k):[[(*name.split(','),s.lambdify(z,s.sympify(val),'mpmath'))
            for name,val in row.items()] for row in rows] for k,rows in obj.items()}

def pp_closed(zz):
    # B4_Ff(e^-1, e^0, e^1) and bare RV_Fff(e^-2, e^-1, e^0), PP only.
    with mp.extradps((len(zz) if isinstance(zz,str) else 0)+10):
        zz=mp.mpf(zz)
        if not 0<zz<1:raise ValueError('0<z<1')
        with mp.extradps(int(-7*mp.log10(zz)-2*mp.log10(1-zz))+8):
            l=mp.log(zz);q=mp.log1p(-zz)
            z2,z3=mp.zeta(2),mp.zeta(3)
            li=mp.polylog(2,zz)
            a=z3+l*q*q/2+q*mp.polylog(2,1-zz)-mp.polylog(3,1-zz)
            H={'':1,'1':-q,'01':li,'11':q*q/2,'001':mp.polylog(3,zz),
               '011':a,'101':-q*li-2*a,'111':-q**3/6}
            y=[]
            for k in (1,2):
                d0,d1,d2=[mp.fsum(H[w]*z2**int(i)*z3**int(j)*f(zz) for w,i,j,f in row) for row in table()[k]]
                L=-l-(1+k)*q
                y.append((d0,d1+L*d0,d2+L*d1+L*L*d0/2))
            a,(d0,d1,d2)=y
            b=mp.mpf(2)/3;c=mp.mpf(5)/3;v=mp.mpf(28)/9-7*z2/2
            res=[-x for x in a]+[b*d0,b*(d1+c*d0),b*(d2+c*d1+v*d0)]
    return tuple(+q for q in res)
