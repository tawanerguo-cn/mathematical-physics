"""a^3 leading and next-to-leading dimensional poles from RR, RV and VV.
All functions on 0 < z < 1, in CDR and divided by the d-dimensional Born rate.
The three hard legs are q, qbar, g. No endpoint distributions are included.
"""
from __future__ import annotations
import functools
import json
import mpmath as mp
import sympy as s
from ibp_de import OUT, z, u, e
from ibp_three import tree_epsilon

F, C, f = s.symbols('CF CA f')     # f = TF nf
beta=(11*C-4*f)/3
A, A1, W, H = s.symbols('A A1 W H')
lz, lt, D = s.symbols('lz lt L2z')
tau=1-z

def vv(S,J):
    # log |Z|^2 in a=alpha/(2*pi), then exponentiate
    gp=-4*S
    return (gp**2/32,gp*J/4-3*beta*gp/32)

def rv(S,c,ell,ng):
    # subtracted tree real x hard virtual, splitting UV, bare one-loop soft and hard-collinear
    cqq=-2*f*ng/3
    c_delta=C*(c-cqq)+(2*F-C)*cqq
    return (-S*S-C*S/4,2*S*(ell-c)-beta*S/2+C*ell/2-c_delta/2)

def rr(S,c,ell,ng):
    # independent real, ordered non-Abelian real, regular AP components
    cqq=-2*f*ng/3
    c_delta=C*(c-cqq)+(2*F-C)*cqq
    return (S*S/2+C*S/4,S*(c-ell)-C*ell/2+c_delta/2+S*beta/8)

def high_poles(S,c,ell,ng):
    out={'VV':vv(S,ell-c),'RV':rv(S,c,ell,ng),'RR':rr(S,c,ell,ng)}
    assert all(not s.expand(sum(xs)) for xs in zip(*out.values()))
    return out

def antenna_checks():
    N,n=s.symbols('N nf')
    rep={C:N,F:(N**2-1)/(2*N),f:n/2}
    # Integrated dipole/tripole matrix elements from hep-ph/0403057,
    # hep-ph/0502110 and hep-ph/0501291 respectively.
    ref={
        'qqbar':((2*F,3*F,0,0),
                ((N-1/N)*(-5*N/4+1/N), (N-1/N)*(-67*N/12+3/N+n/3)),
                ((N-1/N)*(3*N/4-1/(2*N)), (N-1/N)*(65*N/24-3/(2*N)-n/12))),
        'gg':((2*C,beta,0,2),
              (-9*N**2/2, -121*N**2/6+10*N*n/3-n/(3*N)),
              (5*N**2/2, 121*N**2/12-3*N*n/2+n/(3*N))),
        'gluino_g':((2*C,3*C/2+beta/2,0,1),
                   (-9*N**2/2,-56*N**2/3+2*N*n-n/(6*N)),
                   (5*N**2/2,37*N**2/4-5*N*n/6+n/(6*N)))}
    errs={}
    for name,(params,U,R) in ref.items():
        p=high_poles(*params)
        errs[name]=[s.cancel(x.subs(rep)-y) for x,y in zip(p['RV']+p['RR'],U+R)]
        assert not any(errs[name])
    return errs

def catani_check():
    # hep-ph/0112081 Eqs. 4.2--4.6, two highest poles, including 1x1
    N,U,V,w=s.symbols('N lnU lnV lnW')
    subs={C:N,F:(N**2-1)/(2*N)}
    S=2*F+C
    J=2*F*w+C*(U+V-w)-3*F-beta/2
    p=vv(S,J)
    # projected 2 Re I1 at order eps^-2 and eps^-1
    m=-2*N+1/N
    n=N*(U+V)-w/N-3*N/2-beta.subs(subs)/2+3/(2*N)
    c=(m*m/2,m*n+beta.subs(subs)/2*(-m+m/4))
    err=[s.cancel(q.subs(subs)-r) for q,r in zip(p,c)]
    assert not any(err)
    return err

def logmom(n):
    """[1, log u, log t, log(1-t)] moments of u^n, u=1-zt."""
    def I(n):
        m=n+1
        return (1-tau**m)/(z*m) if m else -lt/z
    m=n+1
    L=-(I(n)+tau**m*lt/z)/m if m else -lt**2/(2*z)
    T=(-sum(I(j) for j in range(m))/m if m>0 else
       sum(I(j) for j in range(m,0))/m if m<0 else -D/z)
    R=tau**n*T.xreplace({z:-z/tau,lt:-lt,D:-D-lt**2/2})
    return tuple(map(s.cancel,(I(n),L,T,R)))

@functools.lru_cache(1)
def moments():
    """Exact measured angular basis without CF. W=log W, H=log(UV/W) insertions."""
    x=(1-u)/z
    y=(1-x)/u
    total=[0]*4
    for qg,(U,V,w) in enumerate(((1-y,1-x,z*x*y),(z*x*y,1-x,1-y))):
        fac=2 if qg else 1
        expr=s.cancel(fac*x*x*y*y/(2*u)*((1-e)*(U/V+V/U)+2*w/(U*V)-2*e))
        num,den=s.fraction(expr)
        (k,),d=s.Poly(den,u).terms()[0]
        for (j,),h in s.Poly(num,u).terms():
            n=j-k
            I,L,T,R=logmom(n)
            c=s.factor(h.subs(e,0)/d)
            dc=s.factor(h.diff(e)/d)
            B=dc*I+c*(-(lz+lt)*I-2*(T+R-L))
            Wt=(lt*I+T-L) if qg else (lz*I+T+R-L)
            Ht=((lz-lt)*I+2*R) if qg else (lt-lz)*I
            for i,v in enumerate((c*I,B,c*Wt,c*Ht)):
                total[i]+=v
    return tuple(s.factor(x) for x in total)

def color_table():
    p=high_poles(2*F+C,3*F+beta/2,s.Symbol('ell'),1)
    def project(pair):
        r,t=pair
        s0=t.subs({'ell':0})
        s1=(t-s0).diff('ell')
        return (F*r*A,F*(r*A1+s0*A+s1*(2*F*W+C*H)))
    colors=(F**3,F**2*C,F*C**2,F**2*f,F*C*f,F*f**2)
    table={}
    for name,v in p.items():
        q=[s.Poly(x,F,C,f) for x in project(v)]
        table[name]={str(c):tuple(s.factor(x.coeff_monomial(c)) for x in q) for c in colors}
    for color in map(str,colors):
        for i in (0,1):
            assert s.expand(sum(table[k][color][i] for k in table))==0
    return table

@functools.lru_cache(1)
def basis_fun():
    return s.lambdify((z,lz,lt,D),moments(),'mpmath')

def basis(z0):
    z0=mp.mpf(z0)
    if not 0<z0<1: raise ValueError('requires 0 < z < 1')
    with mp.extradps(12+int(-6*mp.log10(z0)-2*mp.log10(1-z0))):
        val=basis_fun()(z0,mp.log(z0),mp.log1p(-z0),mp.polylog(2,z0))
    return tuple(+x for x in val)

def direct(z0):
    z0=mp.mpf(z0)
    def integrand(t,weight):
        if not t or t==1: return mp.mpf(0)
        u=1-z0*t
        y=(1-t)/u
        b=t*t*y*y/(2*u)
        v=1-t
        result=0
        for mult,r,w in [(1,1-y,z0*t*y),(2,z0*t*y,1-y)]:
            if not r or not w: continue
            t0=b*(r/v+v/r+2*w/(r*v))
            result+=mult*t0*(mp.log(w) if weight==0 else mp.log(r*v/w))
        return result
    vals=[mp.quad(lambda t:integrand(t,k),[0,.5,1]) for k in (0,1)]
    return tuple(tree_epsilon(z0,1))+tuple(vals)

def main():
    mp.mp.dps=42
    table=color_table()
    formulas=dict(zip(('A','A1','W','H'),moments()))
    rows={}
    funcs={key:{c:s.lambdify((A,A1,W,H),v,'mpmath') for c,v in d.items()} for key,d in table.items()}
    for x in ('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99'):
        vals=basis(x)
        refs=direct(x)
        err=max(abs(p-q) for p,q in zip(vals,refs))
        assert err<mp.mpf('1e-34')
        row={key:{c:tuple(fun(*vals)) for c,fun in d.items()} for key,d in funcs.items()}
        rows[x]=dict(values=row,basis=vals,max_abs_basis_err=err)
        print(x,mp.nstr(err,6),list(map(lambda x:mp.nstr(x,13),row['RR']['CA**2*CF'])))
    result={'ordering':['eps^-4','eps^-3'],'variables':'f=TF*nf, lz=log(z), lt=log(1-z), L2z=Li2(z)',
            'basis_without_CF':formulas,'color_table':table,
            'antenna_checks_RV4_RV3_RR4_RR3':antenna_checks(),'catani_VV':catani_check(),
            'dps':mp.mp.dps,'points':rows}
    (OUT/'ibp_poles.json').write_text(json.dumps(result,indent=2,default=str)+'\n')
    print(formulas,table)

if __name__=='__main__':
    main()
