"""Evaluate the FAf contact again by products of Euler beta functions only."""
import json
from functools import lru_cache
from math import prod
from flint import fmpq_poly as Poly
import sympy as sy
from v20jthirteen_contact import (ctx,Star,FractionChart,Set,squeezed,top,results,
                                  dest,data,labels,P,pp)


@lru_cache(None)
def shift(n,a):
    # Gamma(n+ab)/Gamma(1+ab) = N/D.
    y=prod((Poly([k,a])for k in range(min(1,n),max(1,n))),start=Poly([1]))
    assert y
    if n>0:return y,Poly([1])
    return Poly([1]),y


def factors(p,z):
    if p==(4,):
        w,s,r,d,y,x,g,h=z
        a=r+1
        t=w+1+a+d
        return [(a,2,-d-a,-1),(s+1,1,-h-s-1,7),(t,1,-h-s-1-t,6),
                (x+1,4,-g-h-s-1-t-x-1,4)]
    w,d,c,s,r,y,x,g,h=z
    a=r+1
    t=c+1
    return [(a,1,-h-a,7),(t,0,-h-a-t,7),(s+1,1,-h-a-t-s-1,6),
            (x+1,4,-g-h-a-t-s-1-x-1,4),(w+1-a-t,-1,-d-h-w-1,2)]


def reduce_beta(p,F):
    # The common Gamma(1+rb) terms telescope and are restored at the end.
    S,T=Poly([]),Poly([1])
    for z,u in F.items():
        assert u.prec>=9
        assert len(u.coeffs())<=5
        A,B=Poly(u.coeffs()),Poly([1])
        for n,a,m,b in factors(p,z):
            q,r=shift(n,a)
            x,y=shift(m,b)
            t,w=shift(n+m,a+b)
            A*=q*x*w
            B*=r*y*t
        S,T=S*B+A*T,T*B
        g=S.gcd(T)
        S,T=S//g,T//g
    S*=8
    T*=Poly([0,1])*Poly([1,1])*Poly([1,2])
    b=sy.Symbol('b')
    def poly(t):
        return sum(sy.Rational(str(a))*b**i for i,a in enumerate(t.coeffs())if a)
    return sy.factor(poly(S)/poly(T))


def test():
    ctx.cap=15
    saved=json.loads(dest.read_text(encoding='utf8'))
    b=sy.Symbol('b')
    # Exp[-3 EulerGamma b] Gamma(1-2b) Gamma(1-b) Gamma(1+2b)
    #  * Gamma(1+6b) Gamma(1+4b)^2/Gamma(1+8b)^2.
    logG=0
    for k in range(2,5):
        t=sum(r**k for r in (-2,-1,2,6,4,4))-2*8**k
        logG+=(-b)**k*t*sy.zeta(k)/k
    G=sy.series(sy.exp(logG),b,0,5).removeO().expand()
    assert G==1-sy.Rational(17,4)*sy.pi**2*b**2+227*sy.zeta(3)*b**3-sy.Rational(4133,480)*sy.pi**4*b**4
    H0=0
    parts=[]
    for key,V in data().items():
        idx,I,p,J=key
        if idx!=26 or 4 not in p:continue
        assert all(j<=1 and sum(t for t in d if t>0)<=1 and 1-sum(d) in (1,2) for j,X,d,z,h in V[4])
        R=(Star if p==(4,)else FractionChart)(I,p,J)
        D,E=R.lean(R.expression(4,V[4]))
        H,F,o=top(*squeezed(D,E,p,R.vars),R.vars)
        names=[str(pp(t))for t in Set(H).keys]
        rates=[int(H[t][0,0])for t in Set(H).keys]
        if p==(4,):
            assert names==['w','s','r','r + w','y','x','x + y','x + y + s + w']
            assert rates==[0,1,2,-1,4,4,-2,-8]
        else:
            assert names==['w','w + 1','c','s','r','y','x','x + y','x*w + x + y*w + y + r*w + s*w + s + c*w']
            assert rates==[0,6,0,1,1,4,4,-2,-8]
        u=reduce_beta(p,F)
        num,den=(t.expand()for t in sy.fraction(sy.cancel(b**3*u)))
        assert den.coeff(b,0)
        a=[]
        for k in range(5):
            a.append((num.coeff(b,k)-sum(a[j]*den.coeff(b,k-j)for j in range(k)))/den.coeff(b,0))
        H0+=u
        old,=[v for v in saved['rows']if v['color']==4 and tuple(v['edges'])==p]
        ans=(G*sum(v*b**(i-3)for i,v in enumerate(a))).expand()
        for i in P:
            assert not sy.expand(ans.coeff(b,i)-sy.sympify(old['b'].get(str(i),'0'))),(p,i)
        parts.append(dict(p=p,terms=len(F),rational=str(u),checked=list(P)))
        print('beta',p,len(F),u,flush=True)
    assert len(parts)==2
    assert sy.cancel(H0-(6*b+1)*(2*b**3+10*b**2+7*b+1)/(b**3*(2*b+1)*(8*b+1)**2*(8*b+3)**2*(8*b+5)))==0
    for c,label in enumerate(labels):
        for i,z in zip(P,saved['values'][label]):
            total=sum(sy.sympify(v['b'].get(str(i),'0'))for v in saved['rows']if v['color']==c)
            assert not sy.expand(total-sy.sympify(z))
    print('total',sy.factor(H0),flush=True)
    out=dict(color='FAf',scope='Exact rational factors times common gamma function. Checked through b^1.',
             common=str(G),parts=parts,rational=str(sy.factor(H0)),all_colours_readded=True)
    (results/'v20jthirteen_contact_beta.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':test()
