"""One q -> qgg leg, pure FFA. The expansion variable in the Euler algebra is b=nu/2."""
from v20mixtri_kernel import kernel,t
from v20rvjet_euler import Push,pack,Mat,eye,R,b,Q,Euler,Y,X,a,h,P,ident,Series,NQ,shape
from v20rvjet_rat import reg,gamma,combine,poch
from v20jpent_seed import axis
from v20jpent_finala import Integrals
from functools import lru_cache
from math import prod
from pathlib import Path
import sympy as s,json,time,contextlib
root=Path(__file__).resolve().parents[1]
# U,V run on finite segments. y,z are energy ratios y/x,z/x in this chart.
U,V,y,z=h,Y,X,a
S=1+y+z
def terms():
    N,D=kernel()
    assert D==-2*t.a*t.b*t.c**2*t.s**2*t.y*t.z*(1-t.x)**2
    for ex,w in N.terms():
        j,k,l,d,e=map(int,ex[2:7])
        assert j+k+l==4
        L=[(y,e-1),(z,-1),(y+z,-2),(S,2-d-e),
           (U,j-1),(z-U,-j),(V,k-1),(y-V,-k),(U+V,l-2),(1+U+V,1-l)]
        q=R(-w)*poch(l-1,2)/8/poch(1-j,-1)/poch(1-k,-1)/poch(2,4)
        yield tuple((p,n)for p,n in L if n),0,q
def chain(delta):
    A=[(y,1),(z,1),(S,-delta),(U,1),(z-U,-1),(V,1),(y-V,-1),(U+V,2),(1+U+V,-2)]
    G=[]
    for name in ['h','Y','X']:
        J=Push([(p,s.Matrix([[n]]))for p,n in A]if not G else G[-1].next,name,extra=[(y+z,None),(S,None)]if name=='X'else None)
        G.append(J)
    return G

def raw(G,log=False):
    T=pack(terms(),0)
    print('rows',shape(T),flush=True)
    for xp in G:
        op=Euler(xp)
        with contextlib.redirect_stdout(None if not log else __import__('sys').stdout):
            T=op.run(T)
        print(xp.name,shape(T),flush=True)
    return T
def tangents(G,cap=5):
    from v20rvjet_period import sym
    E,F=G[:2]
    v=[]
    for soft in [False,True]:
        wz=s.S.Zero if soft else s.S.One
        wv=s.Rational(-1 if soft else 1,3)
        def W(r):return wz-2*wv if r==U else wz if r in (U-z,z-U) else wv if r==U+V else s.S.Zero
        T=sum((W(r)*sym(m)for r,m in zip(E.poles,E.M)),s.zeros(1))
        assert T==s.zeros(1)
        A=s.Matrix([q for r,m in zip(E.poles,E.B)if m is not None for q in W(r)*sym(m)])
        j=4 if soft else 1
        B0=s.zeros(F.n,1);out=[]
        for r,m,C in zip(F.poles,F.M,F.B):
            a0=s.Rational(1,j)if r==V else s.S.One if r in (y-V,V-y) else s.S.Zero
            B0+=a0*sym(m)*A
            if C is not None:out.extend(a0*sym(C)*A)
        assert not any(B0),(j,B0)
        g1=[1,-3]if soft else [3,-1]
        arg=g1+[j,-1]
        den=[sum(g1),j-1]
        g=gamma([(1,z0)for z0 in arg],[(1,z0)for z0 in den])[1]
        v.append([x*s.Matrix(out)for x in reg(g)[:cap+1]])
    return [x+q for x,q in zip(*v)]
def initial(G,cap=5):
    return axis(G[2],tangents(G,cap),'aX')

def answer(G,T):
    A=Integrals(G,initial(G))
    R0=A.contract({k:Series([0]+v.coeffs()[:7],prec=NQ)for k,v in T.items()})
    assert not R0[-6] and not R0[-5]
    g=reg(gamma([(1,2)],[(1,-1),(1,-1),(1,4)])[1])
    return [s.expand(2**(-k)*sum(R0[k-j]*g[j]for j in range(k+5)))for k in range(-4,1)]
def sample(delta):
    G=chain(delta)
    vals=answer(G,raw(G))
    return vals
def reconstruct(table):
    # Exact degree bound from the endpoint powers, see tests/v20mixtri_bound.py.
    nodes=list(table)
    d=s.Symbol('d')
    polys=[]
    for j in range(5):
        poly=s.interpolate([(k,table[k][j])for k in nodes[:j+1]],d)
        assert all(s.expand(poly.subs(d,k)-row[j])==0 for k,row in table.items())
        polys.append(s.expand(poly))
    return polys,[f.subs(d,0) for f in polys]
def run():
    table={}
    for d in range(3,10):
        with contextlib.redirect_stdout(None):val=sample(d)
        print('tilt',d,val,flush=True)
        table[d]=val
    polys,vals=reconstruct(table)
    W={'powers':list(range(-4,1)),'values':list(map(str,vals)),'decimals':[str(x.evalf(40))for x in vals],
       'polynomial_in_delta':list(map(str,polys)),'samples':{k:list(map(str,v))for k,v in table.items()},'normalization':'one q leg, qgg pure FFA, 1/2! included, radial 1/(2 nu) included'}
    print(W,flush=True)
    (root/'results/v20mixtri.json').write_text(json.dumps(W,indent=2)+'\n',encoding='utf8')
    return vals
if __name__=='__main__':run()
