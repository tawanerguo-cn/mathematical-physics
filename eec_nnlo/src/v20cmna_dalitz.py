"""Direct C moments of all three-leg terms of the secondary-mass conversion."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from pathlib import Path
import json,itertools
import sympy as s
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
def read(key):return json.loads((ROOT/'results'/f'{key}.json').read_text(encoding='utf8'))

b,H,A,B,Z2,Z3=s.symbols('b H A B Z2 Z3')
R=s.Rational
def tr(v,n=3):
    if v.is_polynomial(b):q=v.expand()
    else:q=v.series(b,0,n+1).removeO().expand()
    return sum(q.coeff(b,j)*b**j for j in range(n+1))
def polynomial():
    def beta(i,j):
        return tr((1-i*j*Z2*b**2+i*j*(i+j)*Z3*b**3)/(1+(i+j)*b))
    def p(i,j):
        return tr(beta(i,j)*(1-2*(1+i*b)*(1+j*b)/((1+b)*(2+(i+j)*b)*(3+(i+j)*b))))
    k=1-Z2*b*b/2+Z3*b**3/3
    def e(h):return 1+h*b+h*h*b*b/2+h**3*b**3/6
    G=beta(1,1)
    g=tr(2*((1+2*b)*G-1)/b+G*(-2+(1+b)/(2*(3+2*b))),2)
    W=e(A)+e(B)
    U=W-e(H)
    p11=p(1,1)
    pstar=tr((2*tr((k**2-1)*p11*U)+(p11-p(2,1))*W)/b+2*tr(k*k*p11*g),2)
    tau=1+(24*Z2-21)*b/9+(192-312*Z3-294*Z2)*b**2/54
    ang=sum(s.sympify(row[4])*b**j for j,row in enumerate(read('v20angdirect')['hard'][2:]))
    v=tr(pstar+tau/2-ang,2)
    assert v.coeff(b,0)==0
    d=tr(R(2,3)*(1+Z2*b**2-2*Z3*b**3/3)*(e(A)+e(B)-e(H)))
    return v,pstar,tau,ang,d
def contractions():
    v,p,t,ang,d=polynomial()
    assert v.coeff(b,1)==0
    return dict(K=v.coeff(b,2),K_less_D=(v.coeff(b,2)-d.coeff(b,3)).expand(),
                nu2=p.coeff(b,0),nu1=(p+t).coeff(b,1),
                D3=d.coeff(b,0),D2=d.coeff(b,1),D1=d.coeff(b,2),D0=d.coeff(b,3))

def closed_expressions(gpl):
    """Reflect t->1-t and reverse all words; regular endpoints only."""
    from moments_euler import generate
    table={(-1,):s.log(2)}
    for n in range(2,6):generate(n,table)
    def reduce(a):
        word=tuple(1-int(t)for t in str(a)[1:][::-1])
        return (-1)**len(word)*table[word]
    repl={a:reduce(a)for y in gpl.values()for a in y.free_symbols}
    simpler={k:v.xreplace(repl).expand()for k,v in gpl.items()}
    assert not any(v.free_symbols for v in simpler.values())
    return simpler

def exact():
    import v20hard_c as hc
    import moments
    from flint import fmpq
    g=hc.hard._private('amplitude_qqg')
    m=hc.hard._private('amplitude_qqg_moments')
    def conv(expr):
        out=hc.CTX.constant(0)
        for e,c in s.Poly(expr,H,A,B,Z2,Z3).terms():
            val=hc.CTX.constant(fmpq(int(c.p),int(c.q)))
            for n,k in zip(e,(hc.lw,hc.ly,hc.lz,hc.p/6,hc.u)):
                if n:val*=k**n
            out+=val
        return out
    ops={k:hc.records(hc.tree*conv(y))for k,y in contractions().items()}
    ops['J']=hc.records(hc.antenna()[1]+hc.tree*conv((A*A+B*B-H*H)/2+R(67,18)-5*Z2/2))
    old=g.terms_for
    def provider(ch):
        return ops[ch]if ch in ops else old(ch)
    g.terms_for=m.terms_for=provider
    m.reduction=g.reduction
    ans={key:s.expand(6*m.outer(m.calc('zz',key)).subs(s.Symbol('G21'),s.pi**2/12))for key in ops}
    assert not s.expand(ans['nu2']+4*s.pi**2-33)
    ans['B_FA']=s.Poly(moments.cparam(2),moments.CF,moments.CA,moments.F).coeff_monomial(moments.CF*moments.CA)
    from v20cmna_exchange import exact as interference,t31,odd
    ot,bound=t31()
    L=s.log(2)
    tclosed=R(23,64)*s.zeta(4)+s.zeta(2)*L**2/4-L**4/24-s.polylog(4,R(1,2))
    assert abs((ot-tclosed).evalf(48))<bound
    X=interference().subs(odd,tclosed).expand()
    ans['X']=X
    ans['NLO']=s.expand(ans['B_FA']-ans['J']-X)
    ans['shift']=s.expand(ans['K_less_D']+R(26,9)*ans['NLO'])
    ans['nu1']=s.expand(ans['nu1']+R(4,3)*ans['NLO'])
    ans['R_minus_S_nu3']=ans['D3']
    ans['R_minus_S_nu2']=s.expand(ans['D2']+ans['nu2'])
    ans['R_minus_S_nu1']=s.expand(ans['D1']+ans['nu1'])
    ans['H3']=s.sympify(read('v20hard_c')['expression']['FAf'])
    ans['H3_with_shift']=s.expand(ans['H3']+ans['shift'])
    from v17check_moment import exchange
    alt=exchange(48)
    x=exchange(96)
    assert abs(float(X)-x)<2.e-10
    numerical=m.numerical(s.Matrix(list(ans.values())),dps=44)
    decimal={key:float(num)for key,num in zip(ans,numerical)}
    final=closed_expressions(ans)
    assert max(abs((final[k]-num).evalf(35))for k,num in zip(ans,numerical))<s.Rational(1,10**28)
    assert (final['K_less_D']-R(877,4)+37*s.pi**2/6+26*s.pi**4/27+
            3200*s.zeta(3)/9-64*s.pi**2*s.zeta(3)/3-120*s.zeta(5)).expand()==0
    assert abs(float(final['H3'])-float(read('v20hard_c')['decimal']['FAf']))<1.e-12
    p=read('v20angpoints')['points']['C']
    assert abs(decimal['NLO']-p['nlo'][1])<1.e-8
    return dict(measure='6 z(1-z), Born dz',defined_X='6 int_0^1 z(1-z) Bqq(z) dz, Bqq = nlo.identical',
                angular_kernels={k:str(v)for k,v in contractions().items()},
                exact={k:str(v)for k,v in final.items()},gpl={k:str(v)for k,v in ans.items()},
                decimal=decimal,X_numeric=[alt,x],
                t31=str(tclosed),t31_series=str(ot),t31_series_remainder=str(bound))

if __name__=='__main__':
    data=exact()
    print(data['decimal'])
    (ROOT/'results/v20cmna_dalitz.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')

