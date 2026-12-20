"""Checks independent of the χ regulator interpolation."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backr1single_reduce import *
from v20backr1single_eval import prior,trim
from v20backr1single_bridge import bridge
from mpmath import mp
import sympy as sy
def at(r,z):
    def q(p):return mp.fsum(mp.mpf(int(t.p))/int(t.q)*z**k for k,t in enumerate(p.coeffs()))
    return q(r.u)/q(r.v)
def test_support():
    rows=[z for i in range(1016)for z in plans(i)]
    assert len(rows)==886
    lens=Counter()
    for s,M,E,U,k in rows:
        G=geom(M,U);A,V,t=G
        assert len(A)in (2,3)
        lens[len(A)]+=1
        if len(A)==3 and len(V)==2:
            assert (V[0][1]==V[1][1])==(V[0][3]==V[1][3])
    assert sum(lens.values())==886
    print('simplex',lens)
def test_euler():
    mp.dps=39
    b=mp.mpf('0.37');z=mp.mpf('0.45')
    W=b*z/(1+b)*mp.hyp2f1(1,1,b+2,z)
    for i,k,n in [(0,0,1),(-3,2,3),(2,0,1),(0,3,4),(-2,2,1),(1,7,5)]:
        x=mp.fsum(at(t,b)*(W if w else 1)*z**p*(1-z)**q for (w,p,q),t in euler(0,k,i,-n).items())
        y=mp.beta(1+k,1+i+b)*mp.hyp2f1(n,k+1,2+i+k+b,z)
        assert abs(x-y)<mp.mpf('1.e-31')
def test_ibp():
    mp.dps=35
    b=mp.mpf('.4');A,B=3,4
    def integrand(t):
        return t**(A*b)*(1-t)**(B*b)*t*b/(1+b)*mp.hyp2f1(1,1,2+b,t)
    master=mp.quad(lambda t:integrand(t)/t,[0,.5,1])
    g=mp.gamma(1+A*b)*mp.gamma(1+B*b)/mp.gamma(1+(A+B)*b)
    for i,j in [(-2,-1),(-1,2),(0,-2),(1,-1),(2,2)]:
        m,n=bridge(i,j,A,B)
        v=at(m,b)*g+at(n,b)*master
        w=mp.quad(lambda t:t**i*(1-t)**j*integrand(t),[0,.5,1])
        assert abs(v-w)<mp.mpf('1.e-20'),(i,j,v,w)
def test_table():
    def get(name):
        rows=json.loads((results/f'v20backr1single{name}.json').read_text(encoding='utf8'))
        assert not rows['mismatch']
        return {(c,r,j):sy.sympify(v)for c,r,j,v in rows['terms']}
    a,b=get(''),get('_bridge')
    assert a==b
    assert prior()=={k:q for k,q in a.items()if k[2]<-1 and k[1]<0}
    assert all(0<=c<=6 and -5<=r<=0 and -3<=j<=-1 for c,r,j in a)
if __name__=='__main__':
    for t in (test_support,test_euler,test_ibp,test_table):
        t();print(t.__name__,'passed',flush=True)
