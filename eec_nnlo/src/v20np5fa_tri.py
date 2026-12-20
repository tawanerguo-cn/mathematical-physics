"""Ordered qgg and ggg, four-dimensional chain Mellin moments through weight four."""
from functools import lru_cache
from collections import defaultdict
from math import prod
import time,sys,json
from v20np5fa_kernels import load,save,t
from v20rvjet_rat import R,b,s,reg,gamma,put,mat,Q,N
from v20rvjet_lambda import base,mix,shift,add
from v20rvjet_period import push,moments
from v20rvjet_aan import Extended
@lru_cache(None)
def hg(m,n):
    # 2F1(b+m,b+n;1;t*u) in [F,rF'/b]
    A=B=b
    Y=base(0);Z=shift(base(1),c=b)
    H=(0,0,0,0,1);P=(1,0,1,0,0);L=(1,0,1,0,-1)
    for d in (m,n):
        for _ in range(-d):
            y=mix(Y,shift(Y,P,-B/(1-A)),shift(Z,H,1/(1-A)))
            z=shift(mix(Y,shift(y,c=-1)),c=A-1)
            Y,Z=y,z;A-=1
        for _ in range(d):
            y=mix(Y,shift(Z,c=1/A))
            z=mix(Z,shift(Y,L,B),shift(Z,L,(A+B)/A))
            Y,Z=y,z;A+=1
        A,B=B,A
    return Y
@lru_cache(None)
def table(fl):
    # x=t(1-u)/h, z=u(1-t)/h, y=(1-t)(1-u)/h.
    # ordered denominators 16 a c^2 z(1-x)^2 and 8 a^2 c^2 x z(1-x)^2(1-z)^2
    p,d=map(t.read,load('kernels')[fl])
    a,c,x,y,z=t.a,t.c,t.x,t.y,t.z
    qa=fl=='q'
    if not qa:p=-p;d=-d
    assert d==(16*a*c*c*z*(1-x)**2 if qa else 8*a*a*c*c*x*z*(1-x)**2*(1-z)**2)
    out={}
    for e,w in p.terms():
        j,k,l,m=map(int,(e[2],e[4],e[5],e[6]))
        assert not any(e[:2]+e[3:4]+e[7:])
        A=j-(1 if qa else 2)
        B=k-2
        # after extracting h=(1-tu) by Gauss Euler transformation
        # integer powers from x^l y^m/(x^v z(1-x)^2(1-z)^(2v))
        v=0 if qa else 1
        pw=(-1,1+l+m-v-2*v+A,l-v,1+m-1-2+B,-3-l-m+1+2+3*v+1)
        c0,G=gamma(((1+A,1),(1+B,1)),((2+A+B,2),))
        for (dx,i),u in hg(A+1,B+1).items():
            put(out,(add(pw,dx),i,G),u*c0*w/(32 if qa else 16))
    vals={k:v for k,v in out.items()if v}
    assert min(v.val()for v in vals.values())>=-1
    return vals

def matrices(fl,h):
    # regulator u^(2*h*b) (1-u)^(h*b) (1-t*u)^(h*b)
    m= -1 if fl=='q' else 1
    n=2
    a=1+2*h;p=h+(0 if fl=='q'else 2);d=h-(0 if fl=='q'else 2)
    A=s.Matrix([[0,1],[0,0]]);B=s.Matrix([[0,0],[-1,-2]]);I=s.eye(2)
    U=(m*I+A,n*I,d*I+B)
    T=push(U,(s.diag(a*I+A,a*I+A),s.eye(4)*p))
    return U,T
def den(fl,h):
    m=-1 if fl=='q'else 1
    a=1+2*h;p=h+(0 if fl=='q'else 2);d=h-(0 if fl=='q'else 2)
    return s.expand(d*(d-2)*a*a*(a-m-2)*p*(p+2+d)*(p+d))
def at(fl,h):
    h=s.Rational(h)
    U,T=matrices(fl,h)
    assert U[2].det()*T[0].det()*T[1].det()
    E=Extended(U,T)
    R0=E.process(table(fl))
    E.coeff.cache_clear();E.one.cache_clear();E.reduce.cache_clear()
    init=[s.Matrix([1,0])]+[s.zeros(2,1)]*N
    K=moments(*T,moments(U[0],U[1],init))
    val=[s.S.Zero]*5
    for (i,G),v in R0.items():
        g=reg(G)
        for j,q in v.series(3).items():
            assert j>=-1
            for k in range(4-j):
                val[j+1+k]+=q*sum(K[k-l][i]*g[l]for l in range(k+1))
    return list(map(s.expand,val))
def fit(fl):
    # Multiplication by den clears all parameter-dependent inverses.
    # Each additional power of b adds at most one to the parameter degree.
    h=s.Symbol('h')
    D=den(fl,h)
    d=s.degree(D,h)
    M=d+4+1
    L=list(range(5,5+M))
    A=s.Matrix([[s.Integer(i)**j for j in range(M)]for i in L])
    vals=s.Matrix([at(fl,k)for k in L])
    V=(A.inv()*s.diag(*[den(fl,i)for i in L])*vals).applyfunc(s.expand)
    F=(s.Matrix([[h**j for j in range(M)]])*V).applyfunc(s.expand)
    for j,p in enumerate(F):
        assert s.degree(p,h)<=d+j
    for i in [s.Rational(7,5),s.Rational(-1,7)]:
        assert all(not s.expand(p.subs(h,i)-q*den(fl,i))for p,q in zip(F,at(fl,i)))
    powers=[s.cancel(y/D,h).subs(h,0)for y in F]
    assert all(q.is_finite for q in powers)
    return dict(values=list(map(str,map(s.expand,powers))),den=str(D),num=list(map(str,F)))
if __name__=='__main__':
    for fl in (sys.argv[1:]or ('q','g')):
        u=time.time()
        print(fl,len(table(fl)),flush=True)
        info=fit(fl)
        print(fl,info['values'],time.time()-u,flush=True)
        save('tri_'+fl,info)
