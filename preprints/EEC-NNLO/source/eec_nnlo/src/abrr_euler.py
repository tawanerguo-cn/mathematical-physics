"""Exact algebraic/log angular primitive for rational x,y0,rho,z, PP or PG, at D=4."""
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field
from abrr_recoil import grouped
from abrr_strip import born,integrate
from abrr_tree import ROOT
from mpmath import mp
from math import comb
from functools import lru_cache
import json

def algebra(pt,pg):
    x,y0,rho,z=[sp.Rational(str(a)) for a in pt]
    y=y0*(1-x)/(1-z*x)
    m=(1-x)*(1-y0)
    s=m*(1-rho);ab=z*x*y
    A=x-ab;B=y-ab
    Z=z*m/((1-z*x)*(1-z*y))
    D=sp.Symbol('D')
    def col(x,y,quark_c):
        e=rho*m/(1-z*x)
        r=(e if quark_c else y)/(y+e)
        return 2*((1+r*r)/(1-r)-(4-D)/2*(1-r))*born(1-x,1-y-e,s,z*x*(y+e),D)
    CU,CV=(sp.S.Zero if pg else col(y,x,False)),col(x,y,pg)
    residue=(CU/A+CV/B)/rho
    pole=-residue.subs(D,4)
    corr=2*(-pole+residue.diff(D).subs(D,4))
    cu,cv=CU.subs(D,4),CV.subs(D,4)
    F,t=field('t',QQ)
    x,y,rho,z,m,s,ab,A,B,Z,cu,cv=[F(a) for a in (x,y,rho,z,m,s,ab,A,B,Z,cu,cv)]
    U=rho*A*t
    h=rho*B*(t+Z-2*t*Z)
    w=4*(rho*B)**2*t*(1-t)*Z*(1-Z)
    if not pg:
        base=[ab,U,0,A-U,B,rho*m,2*s]
        slope=[0,0,1,0,-1,0,0]
        fix=[0,0,U,A-U+s,1-y,1,1,1-x]
        d=B+s
        neg=6
    else:
        base=[U,ab,0,A-U,rho*m,B,2*s]
        slope=[0,0,1,0,0,-1,0]
        fix=[0,0,ab,A-U+s,1,1,m,1-x]
        d=1-rho*m-U
        neg=4
    Delta=(d-h)**2-w
    @lru_cache(None)
    def terms(i,j,k):
        v=[F(1)]
        for n in (i,j,k):
            v=[a*base[n]+b*slope[n] for a,b in zip(v+[0],[0]+v)]
        return v
    @lru_cache(None)
    def moments(side,k):
        val=d-h if side else h
        if k==-1:
            if side:return (0,0,1)
            return (0,1/(rho*B),0)
        if k==-2:
            assert side
            return (0,0,val/Delta)
        assert 0<=k<=3
        return ([1,val,val**2+w/2,val**3+3*val*w/2][k],0,0)
    @lru_cache(None)
    def master(j,a,b):
        n=j-a
        if not b:return moments(0,n)
        if n==-1:
            assert b==1
            return [0,1/(rho*B*d),1/d]
        return [sum((-1)**k*comb(n,k)*d**(n-k)*moments(1,k-b)[i] for k in range(n+1)) for i in range(3)]
    val=[-cu/U,-cv/(rho*B),F(0)]
    den,mon,M=grouped(4)
    for row,weights in zip(den,M):
        a,b=list(row).count(5),list(row).count(neg)
        pref=F(1)/8
        for k in row:pref/=fix[k]
        coef=[F(0)]*4
        for dots,q in zip(mon,weights):
            if q:
                for j,wj in enumerate(terms(*dots)):coef[j]+=int(q)*wj
        for j,r in enumerate(coef):
            if r:
                for i,v in enumerate(master(j,a,b)):
                    if v:val[i]+=r*pref*v
    val[1]/=t-Z
    Ra,Rb,Rc=[a.as_expr() for a in val]
    T=t.as_expr()
    Z=Z.as_expr()
    assert not Rb.subs(T,Z).has(sp.zoo)
    p=sp.Poly(Delta.as_expr(),T)
    a,b,c=p.all_coeffs()
    h0=(d-h).as_expr().subs(T,0)
    assert h0**2==c and b*b-4*a*c<0
    G,v=field('u',QQ)
    u=v.as_expr()
    a,b,c,h0=[sp.Rational(i) for i in [a,b,c,h0]]
    u0=b/(2*h0)
    u1=(d-h).as_expr().subs(T,1)-h0
    uz=(sp.sqrt(p.eval(Z))-h0)/Z
    assert u0<uz<u1
    tm=(2*G(h0)*v-G(b))/(G(a)-v*v)
    sq=G(h0)+v*tm
    def replace(poly):
        def horner(p):
            out=G(0)
            for j in range(p.degree(),-1,-1):out=out*tm+G(p.get((j,),0))
            return out
        return horner(poly.numer)/horner(poly.denom)
    X,Y,Q=map(replace,val)
    def rational(side):
        arg=((X+side*Y)*sq+Q)*2/(G(a)-v*v)
        f=arg.as_expr()
        assert not f.subs(u,uz).has(sp.zoo)
        if side<0:assert not f.subs(u,u0).has(sp.zoo)
        return f
    return pole,corr,(u0,uz,u1),(rational(-1),rational(1))

def exactprimitive(f):
    # Coefficients of the polynomial part and the pole towers determine the log primitive.
    u=sp.Symbol('u')
    n,d=[sp.Poly(a,u,domain='QQ') for a in f.as_numer_denom()]
    q,r=n.div(d)
    poles=[]
    for g,k in d.factor_list()[1]:
        assert g.degree() in (1,2)
        poles.append((g,k,d.exquo(g**k)))
    return q,r,poles

def numerical(f,a,b):
    cv=lambda x:mp.mpf(str(sp.N(x,mp.dps+8)))
    def coefficients(p):return [cv(x) for x in p.all_coeffs()]
    q,r,poles=exactprimitive(f)
    a,b=cv(a),cv(b)
    out=mp.fsum(cv(c)*(b**(i+1)-a**(i+1))/(i+1) for (i,),c in q.terms())
    for g,k,h in poles:
        gf=coefficients(g)
        if g.degree()==2:
            p,v,t=gf
            disc=mp.sqrt(v*v-4*p*t)
            roots=[(-v+disc)/(2*p),(-v-disc)/(2*p)]
        else:roots=[-gf[1]/gf[0]]
        for i,x in enumerate(roots):
            assert abs(mp.im(x))>0 or not a<=mp.re(x)<=b
            def taylor(poly):
                cs=coefficients(poly)
                n=len(cs)-1
                return [mp.polyval([c*comb(n-i,j) for i,c in enumerate(cs[:max(0,n-j+1)])],x) if n>=j else 0 for j in range(k)]
            num=taylor(r);den=taylor(h)
            for _ in range(k):
                if g.degree()==1:den=[gf[0]*v for v in den]
                else:den=[gf[0]*((x-roots[1-i])*v+(den[j-1] if j else 0)) for j,v in enumerate(den)]
            ratio=[]
            for j in range(k):
                ratio.append((num[j]-sum(ratio[l]*den[j-l] for l in range(j)))/den[0])
                m=k-j
                if m==1:out+=ratio[-1]*mp.log((b-x)/(a-x))
                else:out+=ratio[-1]*((b-x)**(1-m)-(a-x)**(1-m))/(1-m)
    assert abs(mp.im(out))<mp.eps*1e15
    return mp.re(out)

def run(points=None):
    if points is None:points=([.45,.53,.88,.14],[.37,.84,.24,.44],[.42,.47,.62,.88])
    out=[]
    for pt in points:
        for pg in (False,True):
            p,c,b,fs=algebra(pt,pg)
            def value(dps):
                with mp.workdps(dps):
                    return mp.mpf(str(sp.N(c,dps+6)))+sum(numerical(f,a,d) for f,a,d in zip(fs,b,b[1:]))
            f40=value(40);f80=value(80)
            pole,finite=integrate(pt[:3],pt[3],4,pg,64)
            with mp.workdps(80):
                e=abs(f40/f80-1)
                eq=abs(float(f80)/finite-1)
                print(pt,pg,mp.nstr(f80,18),mp.nstr(e,3),eq,flush=True)
                assert e<mp.mpf('1e-25') and eq<1e-9 and abs(float(p)/pole-1)<1e-10
                out.append(dict(x_y0_rho_z=pt,pg=pg,pole=str(p),correction=str(c),
                                 endpoints=[str(v) for v in b],left_right=[str(f) for f in fs],
                                 finite=mp.nstr(f80,60),relative_40_80=mp.nstr(e,8),relative_quadrature=eq))
            (ROOT/'results/abrr_euler.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
