"""Four consecutive edges, measured 01 and poles on 02,23,31."""
from v20last import close
from v20star import rise
from v20treecalc import *
from v20cycle_probe import pols,paths0
from v20jetsch import gamma
class Expr:
    def __init__(self,V):self.D={k:y for k,y in V.items()if y}
    def __add__(self,q):
        if not isinstance(q,Expr):
            assert q==0
            return self
        U=self.D.copy()
        for k,v in q.D.items():U[k]=U.get(k,0)+v
        return Expr(U)
    __radd__=__add__
    def __mul__(self,q):
        if not isinstance(q,Expr):return Expr({k:a*q for k,a in self.D.items()})
        Y=defaultdict(Rat)
        for n,v in self.D.items():
            for k,w in q.D.items():Y[plus(n,k)]+=v*w
        return Expr(Y)
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,q):return self+(-q)
    def __pow__(self,n):
        if n<1:
            if not n:return Expr({(0,)*len(next(iter(self.D))):Rat([1])})
            (k,v),=self.D.items()
            return Expr({times(k,n):1/(v**(-n))})
        if n==1:return self
        return (self**(n-1))*self
    def __truediv__(self,q):return self*(q**-1)if isinstance(q,Expr)else self*Q(1,q)
def swap(k):return (k&3)+((k&4)<<1)+((k&8)>>1)
def orient(key,col):
    I,p,J=key
    L=cases(col)[key]
    assert I[0]==13 and I.count(13)==1
    if p==(0,3,4):return J,L
    assert p==(1,2,4)
    V=[(j,(x,y,s,r),(b,a,d,c,e),h,m)for j,(x,y,r,s),(a,b,c,d,e),h,m in L]
    return tuple(map(swap,J)),V

class Cycle:
    def __init__(self,I,J):
        assert J in ((),(13,),(5,))
        self.n=len(I);self.J=J
        natural=(0,2,3,4,6,7,8)
        fs=pols(J[0]if J else 0,False)
        K=self.K=Set(fkey(f)for f in [*[ring().gens()[i]for i in natural],*fs])
        def mon(f):return Expr({K.product([(f,1)])[1]:Rat([1])})
        x,r,s,u,t,a,d=[mon(ring().gens()[i])for i in natural]
        X,A,B,T,R,H,P,E,S,U,*W=map(mon,fs)
        self.one=x**0
        self.empty=Expr({})
        self.xi=x/X;self.eta=X**-1
        self.x=x*a*t/(X*A*T);self.y=d/(X*B)
        self.k=x*H/(X*A*R*T);self.ell=T/H
        self.keep=a*R/H
        self.w=s/R;self.v=r*s/R
        self.p=x*r/(X*A*R);self.q=(X*B)**-1
        self.z=self.q+self.p+self.v
        self.r=self.k+self.ell*self.z+self.w
        self.Det=x*P/(X**2*A*B*s)
        self.S=S;self.E=E/(X*B);self.U=U
        self.W=self.one if not J else W[0]/(X*B) if J==(13,)else W[0]/(X*A*B*H)
        self.jac=x*a*R/(X**4*A**2*B**2*T*r*s**2*H)
        self.twist=(self.x*self.y*self.Det*U*self.keep)**2*S*self.w*self.v/self.E**8
        (tw,f),=self.twist.D.items()
        self.D={u:Mat([[i]])for u,i in zip(K.keys,tw)}
        self.angle=lru_cache(None)(self._angle)
        self.moment=lru_cache(None)(self._moment)
    def _moment(self,edges,d):
        T=[self.eta,-self.xi]
        h=Rat([1,1]);tilt=Rat([1+d,-2])
        out=self.empty
        for kinds in product(range(3),repeat=len(edges)):
            n=kinds.count(1)
            if n%2:continue
            m,l,k=kinds.count(0),n//2,kinds.count(2)
            V=self.Det**(-k-l)*(rise(Rat([Q(1,2)]),l)*rise(h,m+l)*rise(tilt,l+k)/rise(h,l))
            for t,(i,j)in zip(kinds,edges):
                if t==1:V=V*(T[i]+T[j])
                if t==2:V=V*T[i]*T[j]
            out=out+V
        return out
    def _angle(self,U,V,c,f,d,edges=()):
        # U counts P0^2, V counts P1^2, c counts r P1.P2, f counts z P0.P3.
        if not c and not f:return self.moment(tuple(sorted(edges+((0,0),)*U+((1,1),)*V)),d)
        if c:
            p=[(self.k+self.ell*self.p,(0,1),c-1,f),(self.ell*self.q,(1,1),c-1,f)]
            if c>1:p.append(((self.w+self.ell**2*self.v)*Q(c-1,2),(1,1),c-2,f))
            if f:p.append((self.ell*self.v*Q(f,2),(0,1),c-1,f-1))
        else:
            p=[(self.p,(0,0),c,f-1),(self.q,(0,1),c,f-1)]
            if f>1:p.append((self.v*Q(f-1,2),(0,0),c,f-2))
        return sum((u*self.angle(U,V,i,j,d,tuple(sorted(edges+(pair,))))for u,pair,i,j in p),self.empty)
    def derivative(self,X,j,k):
        # Differentiate r and s before the angular integrations.
        t=Rat([0,1]);h=1+t
        M=[X[2]+1+2*t,X[3]+1+2*t,h-self.n,-5-8*t,Rat([-len(self.J)])]
        A={(0,0,0,0,0):Rat([1])}
        for i in [0]*j+[1]*k:
            B=defaultdict(Rat)
            for m,g in A.items():
                for a in [i,2,3]+([4]if self.J and (i==0 or self.J==(13,))else []):
                    u=list(m);u[a]+=1
                    B[tuple(u)]+=g*(M[a]-m[a])
            A=B
        return A
    def expression(self,data):
        def terms(m):
            for j in range(m+1):
                for c in range(m-j+1):
                    yield j,c,comb(m,j)*comb(m-j,c)*(-2)**c
        C=defaultdict(Rat)
        for n,X,D,z,i in data:
            R,H=D[2],D[1]
            assert D[0]==D[3]==D[4]==-1 and min(R,H)>=0
            d=self.n-R-H
            G=Rat([0]*n+[z])*Rat(gamma(d+3).coeffs())
            for j,c,a in terms(R):
                for k,f,b in terms(H):
                    L=self.angle(H-k-f,R-j-c,c,f,d)
                    T=self.x**(2+X[0])*self.y**(2+X[1])*self.U**(3-self.n+X[1])
                    for (o,p,h,l,m),t in self.derivative(X,j,k).items():
                        A=X[2]+2-o-c
                        B=X[3]+2-p-f
                        assert min(A,B)>=0,(A,B)
                        Y=T*self.keep**(X[3]+1-p)*self.Det**(-1-d)
                        Y=Y*self.S**(1-self.n-h)*self.E**(-5-l)*self.W**(-len(self.J)-m)
                        Y=Y*self.r**A*self.z**B
                        V=Y*L
                        r=G*t*a*b
                        for e,w in V.D.items():C[e]+=w*r
        return (Expr(C)*self.jac).D
