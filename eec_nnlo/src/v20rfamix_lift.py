"""Off-cut lift of the N=1 Gram identities at fixed A,T,W,H."""
from flint import fmpq as Q,fmpq_mpoly_ctx
from functools import lru_cache
from collections import defaultdict
import json
import sympy as sy
import v20rfamix_master as ref
from v20rfamix_base import rows,denominator,results,save_lines,path

K=fmpq_mpoly_ctx.get(('x','y','r','s','E','A','T','W','H','b','reg'))
X,Y,R,S,V,A,T,W,H,B,Z=K.gens()
zero=K.constant(0)
one=K.constant(1)
def mon(a):return K.from_dict({tuple(a)+(0,)*(11-len(a)):1})
class Laurent:
    def __init__(self,p,m=(0,0,0,0,0)):
        self.p=p if hasattr(p,'terms')else K.constant(p)
        self.m=tuple(m)
    @staticmethod
    def cast(t):return t if isinstance(t,Laurent)else Laurent(t)
    def __mul__(self,t):
        t=Laurent.cast(t)
        return Laurent(self.p*t.p,[i+j for i,j in zip(self.m,t.m)])
    __rmul__=__mul__
    def __add__(self,t):
        t=Laurent.cast(t)
        if not self.p:return t
        if not t.p:return self
        base=tuple(map(min,self.m,t.m))
        return Laurent(self.cl(base)+t.cl(base),base)
    __radd__=__add__
    def __neg__(self):return Laurent(-self.p,self.m)
    def __sub__(self,t):return self+(-Laurent.cast(t))
    def __rsub__(self,t):return Laurent.cast(t)-self
    def __pow__(self,n):
        if n<0:
            assert self.p==1,self.p
            return Laurent(one,[k*n for k in self.m])
        return Laurent(self.p**n,[k*n for k in self.m])
    def __truediv__(self,t):return self*Laurent.cast(t)**-1
    def __rtruediv__(self,t):return Laurent.cast(t)/self
    def cl(self,target):
        if not self.p:return zero
        d=tuple(a-h for a,h in zip(self.m,target))
        A=self.p*mon([max(0,k)for k in d])
        if min(d)<0:
            A,t=divmod(A,mon([max(0,-k)for k in d]))
            assert not t,(self.m,target,t)
        return A
    def diff(self,i):
        a=list(self.m)
        k=a[i];a[i]-=1
        return Laurent(k*self.p+K.gen(i)*self.p.derivative(i),a)
x,y,r,s,E=(Laurent(one,[int(j==i)for j in range(5)])for i in range(5))
a,t,w,h,b,z=map(Laurent,(A,T,W,H,B,Z))
u=r*E/y
sig=x+y+r+s
L=11
offset=lambda g:(-L,-L,-L,-L,0 if g else -4)

@lru_cache(None)
def chart(i):
    P,Q0=(h,(t-x*r*E-x*h)/r)if not i else ((t-x*r*E-r*h)/x,h)
    N=(w-t-a+x*r*E)/y
    D=(a-x*r*E-x*y)/(y*r)
    M=1+E-D
    G=4*s*E*P+M*(s+P-N)*(s*E+P-Q0)-(s*E+P-Q0)**2-s*M**2*P-E*(s+P-N)**2
    return D,N,(P if i else Q0),G
def inv(i):
    A0=X*Y+X*R*V+Y*R*A
    T0=X*R*V+X*S*T+R*S*H
    W0=A0+T0-X*R*V+Y*S*W
    return X,Y,R,S,V,A0,T0,W0,S*(H if i else T),B,Z
def den(tag):return denominator(tag,B,Z)
def poly(t):
    p=sy.Poly(sy.cancel(t),ref.x,ref.s,ref.u,ref.b,ref.reg)
    return sum((Q(str(q))*((-x/y)**j)*((-s/y)**k)*u**l*b**m*z**n
                for (j,k,l,m,n),q in p.terms()),Laurent(0))
def symbol_den(tag):return denominator(tag,ref.b,ref.reg)
def clean(P):return [v.cl(offset(g))for g,v in enumerate(P)]

@lru_cache(None)
def jplans():
    file=results/'v20rfamix_j.json'
    if not file.exists():
        from v20rfamix_ibp import jsolve
        sol={(c,i):jsolve(i,c)for c in (0,1)for i in (0,1)}
        file.write_text(json.dumps({str(q):list(map(str,h))for q,h in sol.items()},indent=1)+'\n',encoding='utf8')
    return json.loads(file.read_text(encoding='utf8'))

def j_lift(c,i):
    if c not in (0,1):return [zero,zero]
    D,N,M,G=chart(i)
    P=[Laurent(0),Laurent(0)]
    fs,fx,fv,master=(poly(sy.sympify(k)*symbol_den('J'))for k in jplans()[str((c,i))])
    def dx(F):
        return x*(F.diff(0)-F.diff(2))+(x*E/r-a/(x*r))*F.diff(4)
    def du(F):return y/r*F.diff(4)
    # On the cut v=1+u=-r*d12/x. Split a product pole into E and d12 terms.
    C=[y*r**2/(x*u),y*r]if not i else [-y*r/u,Laurent(0)]
    for j,k in enumerate(C):
        if not k.p:continue
        fs0=k*fs
        P[j]+=((-5-8*b+2*z)*fs0+sig*fs0.diff(3))*G+b*sig*fs0*G.diff(3)
        fx0=k*fx
        v0=3+2*b-i+(2-2*b-i)*x/r-j*(1+x/r)
        P[j]+=(v0*fx0+dx(fx0))*G+b*fx0*dx(G)
    fv0=fv*(y*r**2/x if not i else -y*r*(1+u))
    P[0]+=du(fv0)*G+b*fv0*du(G)
    P[0]+=master*sig*y*s**2*D**i
    return clean(P)

def s_lift(c,i):
    D,N,M,G=chart(i)
    shape=ref.sources(c)[0]
    bb,rr=ref.b,ref.reg
    D0=symbol_den('S')
    q=defaultdict(int)
    for j in (3,2):
        for k,w0 in shape[j,i].items():
            if j==3:
                q[k]+=D0*(2+3*bb-rr)*w0
                if not i:q[k+1]+=D0*(2+3*bb-rr)*w0
            elif not i:q[k]+=D0*w0
    def du(F):return y/r*F.diff(4)
    def rel(m):
        return du(u**m)*G+b*u**m*du(G) if m else du(G)
    U=Laurent(0)
    if i:
        for j in (3,2):
            for k,w0 in shape[j,i].items():
                m=k-1
                q0=D0*w0*((2+3*bb-rr)if j==3 else 1)
                C=poly(q0/(m+2*bb if m else 2))
                U+=C*rel(m)*(x/r if j==2 else 1)
        U*=y*r
        return clean([U,Laurent(0)])
    cm2=sy.cancel(q[-1]/(2*bb-2))
    c0=sy.cancel(q[2]/3)
    cm1=sy.cancel((q[1]-2*c0)/(3*bb-1))
    for m,V0 in [(-2,cm2),(-1,cm1),(0,c0)]:U+=poly(V0)*rel(m)
    U*=(-y*r**2/x)
    phi=sy.cancel(q[0]-(3*bb-2)*cm2-(2*bb-1)*cm1)
    cc=poly(phi/(5+7*bb-2*rr))
    def euler(F):
        return x*F.diff(0)+r*F.diff(2)-(E+a/(x*r))*F.diff(4)
    def ev(K0):
        return cc*((((2+4*b)*K0+euler(K0))*sig-(5+8*b-2*z)*(x+r)*K0)*G
                     +b*sig*K0*euler(G))
    U+=ev(-y**2/(x*E**2)+r*y/(x*E))
    U+=cc*(2+3*b-2*z)*x*y*sig**2
    return clean([U,ev(r)])

def raw_lift(tag,V,c,i):
    D,N,M,G=chart(i)
    C=defaultdict(dict)
    for col,j,xx,d0,n,q,o in V:
        if col!=c or d0[1+3*i]!=-1:continue
        d,g,l,f,k=d0
        m=g if i else k
        a,y0,t,z=xx
        g0=int(l<0)
        assert not g0 or d>=0
        m3=z+1-m-f+int(tag=='S')
        assert m3>=0
        ex=(a,y0,t,m3,d)
        key=tuple(q-v for q,v in zip(ex,offset(g0)))+(0,0,0,0,j,o)
        assert min(key)>=0
        C[g0,l+g0,f,m][key]=Q(n,q)
    out=[Laurent(0),Laurent(0)]
    for (g0,l,f,m),dic in C.items():
        out[g0]+=Laurent(K.from_dict(dic),offset(g0))*M**m*N**f*D**l
    return [den(tag)*p for p in clean(out)]

def raw_delta(tag,V,c,i):
    basic=raw_lift(tag,V,c,i)
    sub=(s_lift if tag=='S'else j_lift)(c,i)
    return [p-q for p,q in zip(basic,sub)]

def drop(P,ax):
    U=P.subs({ax:0})
    return (P-U)//K.gen(ax),U

J=X+Y+R
def residue(tag,arrays):
    # Evaluate Q at E=-y/r in the numerator of Q/d12.
    p,q=arrays
    base=zero
    rem=zero
    for m,v0 in q.terms():
        xx,yy,rr,ss,ee,_,_,_,_,j,o=map(int,m)
        assert min(rr,xx)>=ee
        part=v0*X**xx*Y**yy*S**ss*B**j*Z**o
        base+=part*R**(rr-ee)*(-Y)**ee
        for k in range(ee):
            rem+=part*R**(rr-k)*(-Y)**k*V**(ee-k-1)
    assert (q-base)*R==(R*V+Y)*rem
    p=p-V**4*(Y*rem//X)
    corr=rem//(X*R)
    assert corr*X*R==rem
    if tag=='J':
        U,p0=divmod(p,J)
        T0,q0=divmod(base,J)
        assert not p0 and not q0,(str(p0)[:200],str(q0)[:200])
        return U,T0,corr
    assert not p and not base,(str(p)[:200],str(base)[:200])
    return zero,zero,corr

def classify(tag,V,c,i):
    data=raw_delta(tag,V,c,i)
    out=[]
    for ax in (7,6,5,8):
        pairs=[drop(p,ax)for p in data]
        if any(v[0]for v in pairs):out.append((ax,[v[0]for v in pairs]))
        data=[v[1]for v in pairs]
    if tag=='S':
        assert all(not divmod(p,S**L)[1]for p in data)
        pairs=[tuple(q*S**L for q in drop(p//S**L,3))for p in data]
        out.append((3,[v[0]for v in pairs]))
        data=[v[1]for v in pairs]
    U,T0,corr=residue(tag,data)
    if U or T0:out.append((11,[U,T0]))
    if corr:out.append((5,[zero,corr]))
    return out

if __name__=='__main__':
    for I,J0,l,VV in rows('special'):
        tag='J'if J0 else 'S'
        for c in (0,1,2,4):
            for i in range(2):
                print(tag,c,i,[(ax,tuple(map(len,v)))for ax,v in classify(tag,VV,c,i)],flush=True)
