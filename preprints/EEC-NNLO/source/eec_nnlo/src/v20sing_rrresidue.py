"""Residue in the spectator-cone variable w, exact over Q(r).
No angular roots or numerical projections are used to construct the result."""
from v20sing_rrangle import *
from flint import acb_series as Jet, acb_poly as AP, acb,ctx
P0=Poly([0]);P1=Poly([1]);X=Poly([0,1])
def coeffs(F):
    out=[Poly()for i in range(int(F.degrees()[0])+1)]
    for (i,j),u in F.terms():out[int(i)][int(j)]=u
    return out

def rational(n,d):
    g=n.gcd(d)
    n=n//g;d=d//g
    s=d.leading_coefficient()
    return n/s,d/s
def add_rat(p,q):
    a,b=p;c,d=q;t=b.gcd(d)
    return rational(a*(d//t)+c*(b//t),b*(d//t))

class Residue:
    def __init__(self,p):
        self.c,self.b,self.a=coeffs(p)
        if self.a(1)<0:self.a=-self.a;self.b=-self.b;self.c=-self.c
        self.delta=4*self.a*self.c-self.b*self.b
        assert self.delta(1)>0
    def red(self,x,y,d):
        # (x+y*u)/d, with a*u^2+b*u+c=0.
        g=x.gcd(y).gcd(d)
        if g.is_constant():return x,y,d
        return x//g,y//g,d//g
    def subs(self,F,k):
        # coefficient of tau^k in F(u+tau)
        a,b,c=self.a,self.b,self.c
        x=P0;y=P0;d=P1
        for i in range(len(F)-1,k-1,-1):
            x,y,d=-c*y+a*d*F[i]*comb(i,k),a*x-b*y,a*d
        return self.red(x,y,d)
    def mul(self,U,V):
        a,b,c=self.a,self.b,self.c
        x,y,d=U;s,t,h=V
        return self.red(a*x*s-c*y*t,a*(x*t+y*s)-b*y*t,a*d*h)
    def invert(self,U):
        a,b,c=self.a,self.b,self.c
        x,y,d=U
        return self.red((a*x-b*y)*d,-a*y*d,a*x*x-b*x*y+c*y*y)
    def minus(self,U,V):
        x,y,d=U;s,t,h=V
        g=d.gcd(h);z=d//g;w=h//g
        return self.red(x*w-s*z,y*w-t*z,d*w)
    def get(self,n,d,m):
        B=[self.subs(d,m+j)for j in range(m)]
        inv=self.invert(B[0])
        A=[]
        for j in range(m):
            v=self.subs(n,j)
            for i,c in enumerate(A):
                v=self.minus(v,self.mul(c,B[j-i]))
            A.append(self.mul(v,inv))
        # 2i times the upper residue, after the odd imaginary pieces cancel.
        x,y,p=A[-1]
        return rational(-y,p*self.a)

def decompose(N,D):
    n,d=coeffs(N),coeffs(D)
    out=[];meta=[]
    for f,m in D.factor()[1]:
        if not f.degrees()[0]:continue
        assert f.degrees()[0]==2
        p=Residue(f)
        a,b=p.get(n,d,int(m))
        # Delta has degree <=4. Preserve constants in the square root.
        assert p.delta.degree()<=4
        if not a:continue
        out.append((a,b,p.delta))
        meta.append([int(m),a.degree(),b.degree(),p.delta.degree()])
    return out,meta

def transform(F,m):
    # (1-t)^m F(t/(1-t)).
    out=P0
    for i,h in enumerate(F.coeffs()):
        if h:out+=h*X**i*(1-X)**(m-i)
    return out
def compact(t):
    a,b,p=t
    h=(p.degree()+1)//2
    n=transform(a,a.degree());d=transform(b,b.degree())
    f=transform(p,2*h)
    shift=b.degree()-a.degree()-h-2
    if shift<0:d*=(1-X)**(-shift)
    elif shift>0:n*=(1-X)**shift
    n,d=rational(n,d)
    return n,d,f
def ang_value(out,x):
    return sum(acb(a(x)/b(x))*acb(f(x)).sqrt()for a,b,f in out)
def make_arb(p):
    return AP([acb(c)for c in p.coeffs()])

if __name__=='__main__':
    data=shape(*example())
    for ch in ('same','cross','qg'):
        st=time.perf_counter()
        n,d=combined(data,ch)
        print('bivariate',ch,n.degrees(),d.degrees(),time.perf_counter()-st,flush=True)
        vals,info=decompose(n,d)
        print(info,time.perf_counter()-st,flush=True)
        for a,b,f in map(compact,vals):
            print(a.degree(),b.degree(),f.degree(),bool(b(0)),bool(b(1)),flush=True)

