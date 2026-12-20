"""Closed beta examples, unregulated ordinary moments, regulator symmetry, and archive sums."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_nested import *
from v20backdual import one,Z
from v20backdual_form import tab
from v20backdual_four import average
from v20rvjet_acomp import compress
from v20backdual_c12 import Two
from v20backdual_c27 import C27
from v20rvjet_rat import s
from math import comb

def gamma_series(x):
    return [s.S.One,0,D2*x**2/2,-Z*x**3/3,D2**2*x**4*s.Rational(9,40)]
def productS(x,y):
    return [s.expand(sum(x[i]*y[n-i]for i in range(n+1)))for n in range(5)]
def beta_series(x,y):
    h=[s.S.One,0,0,0,0]
    for v,n in ((x,1),(y,1),(x+y,-1)):
        p=gamma_series(v)
        if n<0:p=[1,0,-p[2],-p[3],p[2]**2-p[4]]
        h=productS(h,p)
    return [q*(x+y)/(x*y)for q in h]
def contract0(M,d,G):
    try:r=M.integrate(d,False)
    finally:M.clear()
    K=M.periods(G)
    v=defaultdict(lambda:s.S.Zero)
    for (i,c),p in r.items():
        for n,q in enumerate(p.coeffs()[:5]):
            if not q:continue
            for k,m in enumerate(K[:5-n]):
                v[c,n+k]+=sum(s.Rational(str(q*m[i,j]))*t for j,t in enumerate(BASIS)if m[i,j])
    return {k:s.expand(q)for k,q in v.items()if q}
def fp(z,x):
    return s.expand(s.cancel(z*x).diff(x).subs(x,0))

def singular():
    # In F(t) the t-beta sum exactly cancels 3b in the Gauss numerator.
    # In A3_C1 the other Gauss function collapses to (1-w)^(-alpha*b).
    x=s.Symbol('x')
    total=0
    for a,c in ((-2,3),(3,-1)):
        for tag in ('A7','A1_A6','A1_C7','A1_A7','A3_C1'):
            p=slopes(tag,a,c)
            A,B,G,D=[r+x*q for r,q in p[:4]]
            if tag=='A3_C1':D-=A
            t=productS(beta_series(A,B),beta_series(G,D))
            if tag=='A1_A7':t=[v/(1-B)for v in t]
            expected=[fp(y,x)for y in t]
            R={((-1,-1,-1,-1,0,0),int(tag=='A1_A7'),0):Series([1],prec=5)}
            val=contract0(Kernel(tag,a,c),R,smooth(()))
            assert all(s.expand(r-val.get((0,j),0))==0 for j,r in enumerate(expected)),(tag,a,c,expected,val)
            total+=5
    return total
def ordinary():
    n=0
    base=(0,)*6
    for M,d,expected in [(Kernel('A3_C7',-2,3),1,[-3-3*D2]),
         (Kernel('A1_A7',-2,3),2,[-5,-2]),(Two(-2,3),2,[-5,D2-1]),
         (C27(-2,3),2,[-5,-5+2*D2])]:
        # t,w flat. <log(1-t+t*w)>=zeta2-2, <log xi>=-zeta2.
        R={(base,i,i):Series([1],prec=5)for i in range(d)}
        v=contract0(M,R,smooth(()))
        for j,k in enumerate(expected):
            assert v.get((j,2),0)==int(j==0 or not isinstance(M,Two)),(j,v)
            assert s.expand(k-v.get((j,3),0))==0,(type(M),k,v)
            n+=2
    M=Nested(-2,3)
    R={(base+(0,)*4,j,j):Series([1],prec=6)for j in range(2)}
    y=Gstage().integrate(R)
    v=contract0(M,y,smooth(()))
    for j,k in enumerate((-4-2*Z,5-2*Z-3*D2)):
        assert v[j,3]==1
        assert s.expand(k-v[j,4])==0,(k,v)
        n+=2
    return n
def symmetry():
    data=json.loads(FILE.read_text(encoding='utf8'))
    n=0
    for k in (3,2):
        for h in tab(k):
            tag=h[0]
            if tag=='A3_A5':continue
            a,c=average(tag)
            x,g=build(h,a,c)
            M=Kernel(tag,a,c)
            v=contract0(M,compress(x,1),g)
            expected=data['families'][str(k)][tag]
            for col,row in expected.items():
                for i,w in enumerate(row):
                    z=s.sympify(w)-v.get((int(col),i),0)
                    assert s.expand(z)==0,(k,tag,col,i,z)
                    n+=1
    return n
def poles():
    hit=0
    for a,l,h in ((-1,-1,-1),(0,-3,-2),(-2,0,-4),(-4,-3,-5)):
        x={(2,-1,-2,1,0,-2,j,a,l,h):Series([j-4],prec=6)for j in range(17)}
        V=dict(principal(x,0,0))
        for t,w,g in ((Q(1,2),Q(2,3),Q(4,7)),(Q(2,5),Q(5,9),Q(7,11))):
            roots=(0,1,1/w,(t-1)/(t*w))
            v=(t,1-t,w,1-w,1-t*w,1-t*(1-w),g,1-g,1-w*g,1-t+t*w*g)
            def mon(p):return prod(z**k for z,k in zip(v,p))
            left=sum(u[0]*mon(p)for p,u in x.items())
            right=sum(f[0]*mon(p)*(g-roots[i])**n for (i,n),G in V.items()for (p,k,c),f in G.items())
            assert left==right,(left,right)
            hit+=1
    return hit
def gauss():
    from mpmath import mp
    with mp.workdps(75):
        b=mp.mpf('.017');t=mp.mpf('.37')
        def poly(p):return sum(b**i*int(v.p)/int(v.q)for i,v in enumerate(p.coeffs()))
        def ev(d,t,F):
            return sum(t**a*(1-t)**c*(F if k else 1)*poly(q.u)/poly(q.v)for (a,c,k),q in d.items())
        n=0
        for fn,d in ((cont,3),(KT,2)):
            F=mp.hyp2f1(d*b,1,1+b,1-t)
            for a,c in product(range(-5,6),range(-5,1)):
                y=ev(fn(a,c),t,F)
                z=mp.hyp2f1(d*b-c,1,a+2+b,1-t)/(a+1+b)
                assert abs(y-z)<mp.mpf('1e-50'),(y,z)
                n+=1
        F=b*t*mp.hyp2f1(1,1,2+b,t)/(1+b)
        for a,m in product(range(-4,5),range(1,6)):
            y=ev(J(a,m),t,F)
            z=mp.hyp2f1(m,1,a+2+b,t)/(a+1+b)
            assert abs(y-z)<mp.mpf('1e-50'),(y,z)
            n+=1
        return n
def run():
    checks={}
    for fn in (singular,ordinary,symmetry,poles,gauss):
        checks[fn.__name__]=fn()
        print(fn.__name__,checks[fn.__name__],usage(),flush=True)
    (results/'v20backdual_check.json').write_text(json.dumps(checks,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
