"""Full-mass four-cycle, normalized by both measured transfer fractions.
The incoming cycle is 02,23,31.  Use the scaled conditional variables
r_original P2 and sigma P3, sigma=(1+a)(1+rho) s_original.
"""
from v20jfull_pack import *
from v20cycle_alt import Alt
from v20cycle import swap
def turn(k,U):
    I,p,J=k
    if p==(0,3,4):return I,J,U
    assert p==(1,2,4)
    return I,tuple(map(swap,J)),[(n,(x,y,s,r),(b,a,d,c,e),q,i)for n,(x,y,r,s),(a,b,c,d,e),q,i in U]
class Square(Alt):
    active=(0,2,3,6,7,8)
    def __init__(self,I,J,sec=None,negative=False,extra=0):
        self.extra=extra
        self.n=len(I);self.J=J
        x,y,r,s,u,v,t,a,d,c,e,w=ring().gens()
        X=1+x;A=1+a;V=1+r;S=1+s
        one=ring().constant(1)
        if sec is None:T,N,B,M,Jac=(1+t,one,1+d,one,[(one,1)])
        elif sec==0:T,N,B,M,Jac=((1+t)*(1+d),d,1+d,d,[(1+d,1),(d,-3)])
        elif sec==1:T,N,B,M,Jac=(1+t,t,(1+t)*(1+d),t,[(1+t,1),(t,-3)])
        else:raise ValueError(sec)
        P=N*M+s*A*T*B
        J3=x*(T-N)*B+(B-M)*T;J12=s*X*B*T+x*B*N+T*M
        J13=S*X*B-B+M
        J5=x*(V*A*T-r*N)*B+T*M+s*A*T*B*X
        H=1+a*V
        L=a+A*r
        Ran=x*H*B*N+T*M+s*X*A*B*T
        Sig=x*r*B*N+L*T*M+s*X*A*B*T*r
        ext={3:J3,12:J12,13:J13,5:J5}
        fs=[x,r,s,t,a,d,X,A,V,S,T,N,B,M,T-N,B-M,P,*[ext[j]for j in J]]
        if negative:fs.extend([Ran,Sig])
        K=self.K=Set(set(k for g in fs for k,n in facts(g)))
        def mon(f):
            c,p=K.product([(f,1)])
            return Expr({p:Rat([c])})
        def merged(F):
            c,p=K.product(F)
            return Expr({p:Rat([c])})
        self.Jac=merged(Jac)
        x,r,s,t,a,d,X,A,V,S,T,N,B,M,k,l,P,*W=map(mon,fs)
        self.one=one=x**0
        self.empty=Expr({})
        self.xi=X0=x/X;self.eta=Y=X**-1
        self.x=X0*k/T;self.y=Y*l/B
        self.A0=X0*(one+a*V)*N/(A*V*T);self.A1=Y*M/(A*V*B)
        self.B0=X0*r*N/T;self.B1=Y*(a+A*r)*M/B
        self.AA=s*(A+a*r)/(A*V**2);self.BB=(a+A*r)*A*r*s
        self.AB=r*s/V
        self.Det=x*P/(X**2*A*T*B*s)
        self.S=S
        self.H=A*V
        self.W=[f/(X*B)if j==13 else f/(X*B*T) if j in(3,12)else f/(X*A*B*T*V)
                for f,j in zip(W,J)]
        self.jac=x*N**2*M**2/(X**4*A*T**2*B**2*r*s**2*a)*self.Jac
        self.twist=(self.x*self.y*self.Det)**2*s**2*a*r/(A*V**2*S**7)
        self.lam02=X0*V*N/(T*s)
        self.beta=l*X*T*r/(M*N*x*a*V**2)
        if negative:
            self.r=W[-2]/(X*A*V*T*B)
            self.z=W[-1]/(X*T*B)
        else:
            self.r=self.A0+self.A1+s/V
            self.z=self.B0+self.B1+A*r*s
        (tw,f),=self.twist.D.items()
        assert not f-1
        self.D={k:Mat([[i]])for k,i in zip(K.keys,tw)}
        self.angle=lru_cache(None)(self._angle)
        self.moment=lru_cache(None)(self._moment)
        self.radial=lru_cache(None)(self._radial)
    def _radial(self,X,j,k):
        b=Rat([0,1])
        M=[X[2]+1+2*b,X[3]+1+2*b,-4-self.n-self.extra-7*b,*([-1]*len(self.J))]
        A={(0,)*len(M):Rat([1])}
        for a in [0]*j+[1]*k:
            T=defaultdict(Rat)
            for i in [a,2,*[3+j for j,m in enumerate(self.J)if m>>(2+a)&1]]:
                for v,c in A.items():
                    h=list(v);h[i]+=1
                    T[tuple(h)]+=c*(M[i]-v[i])
            A=T
        return A
    def expression(self,data):
        def terms(m):
            for j in range(m+1):
                for c in range(m-j+1):
                    yield j,c,comb(m,j)*comb(m-j,c)*(-2)**c
        C=defaultdict(Rat)
        for n,X,D,z,i in data:
            R,H=D[2],D[1]
            assert D[0]in(-2,-1) and D[3]==D[4]==-1 and min(R,H)>=0
            m=-1-D[0]
            d=self.n-R-H+m
            G=Rat([0]*n+[z])*Rat(gamma(d+3).coeffs())
            fixed=self.x**(X[0]+2)*self.y**(X[1]+2)*self.Det**(-1-d)*self.lam02**m
            for j,c,a in terms(R):
                for k,f,b in terms(H):
                    L=self.angle(H-k-f,R-j-c,c,f,d)
                    for (o,p,l,*e),w in self.radial(X,j,k).items():
                        A=X[2]+2-o-c+m;B=X[3]+2-p-f
                        V=fixed*L*self.r**A*self.z**B*self.H**(p-X[3]-2)*self.S**(-4-self.n-self.extra-l)
                        for W,t in zip(self.W,e):V=V*W**(-1-t)
                        h=G*w*a*b
                        for exp,q in V.D.items():C[exp]+=q*h
        return (Expr(C)*self.jac).D
    def get(self,data):
        E={k:Poly(q.coeffs())for k,q in self.expression(data).items()if q}
        return clean(self.D,E)
    @classmethod
    def orders(cls,D):
        return [z for z in paths0([pp(k)for k in D],m=cls.active)if not z[0]and (not z[1]or z[3][-1]==2)]
