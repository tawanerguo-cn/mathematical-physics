"""PP checks using independent raw spin traces, a two-angle rule and the ca3 current."""
import numpy as np
from scipy.special import roots_jacobi
from mpmath import mp
import sympy as s
from v4g_spin import spin
import v4g_reduced as v
import v4g_pp as p
from ca3 import pp_angular

def exact():
    P,Q,S=v.build()
    d=s.Symbol('D')
    for r in [(8,5,6,4,9,7),(2,3,5,7,11,13),(1,1,1,1,1,1)]:
        kin=tuple(s.Rational(t,sum(r)) for t in r)
        W,Y=spin(kin,d)
        def use(poly):
            args=[v.ctx.constant(v.fmpq(int(t.p),int(t.q))) for t in kin]
            h=poly.compose(*args,v.D)
            return sum(s.Rational(int(z.p),int(z.q))*d**int(k[6]) for k,z in h.terms())
        assert s.cancel(W-use(P)/use(v.M)-use(v.swapped(P))/use(v.swapped(v.M)))==0
        assert s.cancel(Y-use(Q)/use(v.M)-use(v.swapped(S))/use(v.swapped(v.M)))==0
    for vrow in p.kernels():
        for tab,order in zip(vrow,(3,2,1)):
            assert all(i+min(j,k)+m>=order for _,_,i,j,k,m,_ in tab)
    a,B,G,D=p.a,p.B,p.G,p.D
    T=B*G
    q=4*a*(a+B+G)+(D-2)*(B+G)**2-4*B*G
    def edge(x):return x.compose(a,v.b,B,G,v.h,v.ctx.constant(0),D)
    for (rr,pp,hh),ref in zip(p.rows(),[(D-4)*(D**2-2*D+4),D**3-4*D**2+4*D+8]):
        r=edge(rr)*(D-4)+edge(pp)*(D-2)*2*(D-3)*(D-1)*T-edge(hh)*a*2*(D-3)*T**2*(D-1)*(D-4)/(D-2)
        assert 16*r==q*ref*T**3

def quadrature(a,B,G,f,D,n):
    t=(D-2)/2
    X,w=roots_jacobi(n,t-1,t-1)
    X=(X[:,None]+1)/2
    Z,h=roots_jacobi(n,t-1.5,t-1.5)
    R=1-a*f/(B*G)
    Y=R+(1-2*R)*X+2*np.sqrt(R*(1-R)*X*(1-X))*Z
    def ang(N):
        M=N.compose(v.a,v.b,v.c-v.b,v.d-v.h,v.h,v.f,v.D)
        V=sum((int(c.p)/int(c.q))*a**k[0]*(B*X)**k[1]*B**k[2]*G**k[3]*(G*Y)**k[4]*f**k[5]*D**k[6]
              for k,c in ((tuple(map(int,i)),c) for i,c in M.terms()))
        V/=B*X*G*Y*f**2*(B+f)**2*(G+f)**2
        return float(w@V@h/(sum(w)*sum(h)))
    P,Q,S=v.build()
    return ang(2*P),ang(Q+S)

def main():
    mp.dps=40
    exact()
    for x,y,z in [('.375','.5','.5'),('.25','.52','.9')]:
        x,y,z=map(mp.mpf,(x,y,z))
        a=z*x*y
        B,G,f=x-a,y-a,1-x-y+a
        W,Y=p.laurent(a,B,G,f,1)
        assert W[0]==0 and Y[0]
        assert abs(W[1]+3*pp_angular(x,y,z)/2)<mp.mpf('1e-30')
        ref=p.angular(a,B,G,f,14)
        val=quadrature(*map(float,(a,B,G,f)),14,72)
        err=max(abs(q-r)/(1+abs(r)) for q,r in zip(val,ref))
        print(z,'relative to 1+abs',err)
        assert err<mp.mpf('2e-10')
    print('OK')
if __name__=='__main__':main()
