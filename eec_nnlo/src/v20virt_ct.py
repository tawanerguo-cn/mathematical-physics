"""Exact reduction of the four-dimensional x-integral in v20virt_grid.col_ct.
No use of the complete RV matrix element and no fits to angular data.
"""
from functools import lru_cache
from pathlib import Path
import json
import sympy as s
import numpy as np
from v20virt_grid import root, hard, qv, gv, pv, colors, Z as Z2, col_ct
from mpmath import mp
Z,V,T=s.symbols('Z2 Z3 Z4')
F,N,f,G,D,v=s.symbols('F N f G D v')
@lru_cache(None)
def moment(n,a,b):
    # Finite part of int x^n log(x)^a log(1-x)^b dx
    if n==-1:
        if not b:return s.S.Zero
        return {(0,1):-Z,(0,2):2*V,(1,1):V,(1,2):-T/2,(2,1):-2*T,(0,3):-6*T}[a,b]
    if n==0:
        # Differentiate exp(sum (-1)^j zeta(j)(x^j+y^j-(x+y)^j)/j)/(1+x+y)
        if a==0 or b==0:return s.Integer((-1)**(a+b))*s.factorial(a+b)
        if a+b==2:return 2-Z
        if a+b==3:return -6+2*Z+2*V
        raise ValueError((a,b))
    # B(n+1+x,1+y)=(n+x)/(n+1+x+y)*B(n+x,1+y)
    t=n*moment(n-1,a,b)
    if a:t+=a*(moment(n-1,a-1,b)-moment(n,a-1,b))
    if b:t-=b*moment(n,a,b-1)
    return s.expand(t/(n+1))
def dilog(n):
    # int x^n log(x(1-x)) Li2(x)
    k=n+1
    A=(Z+moment(n,0,1))/k
    B=(moment(n,1,1)-A)/k
    C=(-Z*s.harmonic(k)+moment(n,0,2)-moment(-1,0,2)-sum(moment(i-1,0,1)/i for i in range(1,k+1)))/k
    return s.expand(B+C)
def dilog_y():
    # int log(x(1-x)) Li2(x)/(1-x)
    return -Z**2-moment(-1,2,1)-moment(-1,1,2)+T+Z**2/2
def reduce(t):
    return s.expand(t).subs(Z**2,5*T/2).expand()
def expressions():
    def integral(terms):
        def J(a,b):
            return sum(c*(moment(n,a,b) if n!=-2 else moment(-1,b,a))for n,c in terms)
        def P(a,b):return J(a+1,b)+J(a,b+1)
        return map(reduce,(P(0,0),P(1,0),P(0,1),P(1,1)))
    I,L,M,U=integral([(-2,2),(0,-1),(1,-1)])
    q=2*(I*(F*G+F*(5*N-2*F)*Z)+v*((F-N/2)*L+N*M/2)
       +F*(2*F-N)*U+2*F*(F-N)*(2*dilog_y()-dilog(0)-dilog(1))-2*F*(N-F))
    I,L,M,U=integral([(-1,1),(-2,1),(0,-2),(1,1),(2,-1)])
    g=2*(N*(I*(G+3*N*Z)+v*(L+M)/2+N*U)-N*(N-2*f)/3)
    I,L,M,U=integral([(0,1),(1,-2),(2,2)])
    beta=(11*N-4*f)/3
    p=2*f*(I*(D+(8*F-5*N)*Z-2*(3*F-beta)+N-2*F+(N+4*f)/9)+v*(L+M)/2+N*U)
    return {k:reduce(t) for k,t in zip(('q','g','p'),(q,g,p))}
@lru_cache(None)
def functions():
    return [s.lambdify((F,N,f,G,D,v),t.subs({Z:Z2,V:1.2020569031595943,T:np.pi**4/90}),'numpy') for t in expressions().values()]
def closed(h,a,b):
    q,g,p=functions()
    def add(h,a,b,is_g):
        t,c,d=hard(h,a,b)
        def term(F,N,f):
            wg=F*(c+2*qv)+N*(d+2*gv)+f*2*pv
            wd=F*(c+4*qv)+N*d
            if is_g:
                v=N*(np.log(a)+np.log(b))
                return (g(F,N,f,wg,wd,v)+p(F,N,f,wg,wd,v))*t
            v=(2*F-N)*np.log(h)+N*np.log(a)
            return q(F,N,f,wg,wd,v)*t
        return colors(term)
    return add(h,a,b,True)+add(a,b,h,False)+add(b,a,h,False)
def verify():
    h=np.array([.24,.61,.08]);a=np.array([.18,.13,.87]);b=1.-a-h
    x=closed(h,a,b)
    check=[]
    for n in (20,40,60):
        y=col_ct(h,a,b,n)
        err=float(np.max(abs(x-y)/(1+abs(x))))
        check.append(dict(n=n,scaled=err))
        print(n,err,flush=True)
    assert err<1e-7
    return check
def soft_constants(digits=45):
    with mp.workdps(digits+10):
        c=mp.mpf(1)/4
        def A(j,t,h=1):
            return sum((-1)**k*mp.factorial(j)/mp.factorial(j-k)*mp.log(t)**(j-k)*mp.polylog(k+1,t/h)
                    for k in range(j+1) if t!=h or k==j)
        ans=[]
        for j in [1,2,3]:
            u=3*c
            ans.append(A(j,1)-A(j,1,2)+(-mp.log(u))**(j+1)/(j+1)+(-1)**j*(A(j,1)-A(j,u))
                    +A(j,1/u,2)-A(j,1,2))
        weight=mp.mpf(0);total=mp.mpf(0)
        for n in range(1,2*(digits+10)):
            total+=weight*c**n/(n*n)
            weight+=mp.mpf(1)/(n*n)
        ans.append((mp.zeta(2)*mp.polylog(2,c)-7*mp.zeta(4)/4-total)/4)
        return [mp.nstr(x,digits) for x in ans]
if __name__=='__main__':
    print(expressions())
    obj=dict(scope='FP of four-dimensional C projection after the t and x integrations, T3 stripped. Use G=W_G[2], D=W_E[2], v=sum_{j!=i} c_ij log s_ij.',expressions=expressions(),checks=verify())
    from v20virt_grid import soft_universal
    obj.update(soft_constants=soft_constants())
    obj['soft_check']=float(max(abs(soft_universal()-np.array(obj['soft_constants'],dtype=float))))
    print(obj['soft_constants'],obj['soft_check'])
    assert obj['soft_check']<1e-11
    (root/'results/v20virt_ct.json').write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf-8')
