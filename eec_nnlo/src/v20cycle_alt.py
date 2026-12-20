"""The second chart uses V=x/G, z0=x*s/G and z1=(1+d)*(1+s)/G."""
from v20cycle import *
from v20cycle_axis import polynew
class Alt(Cycle):
    def __init__(self,I,J):
        self.n=len(I);self.J=J
        assert J in ((),(13,),(5,))
        self.order=(2,6,4,8,3,0,7)
        fs=polynew(J[0]if J else 0)
        K=self.K=Set(fkey(f)for f in [*[ring().gens()[i]for i in self.order],*fs])
        def mon(f):return Expr({K.product([(f,1)])[1]:Rat([1])})
        x,r,s,u,t,a,d=[mon(ring().gens()[i])for i in sorted(self.order)]
        A,B,T,S,G,L,P,E,H,U,*W=map(mon,fs)
        Q=self.one=x**0
        self.empty=Expr({})
        self.xi=x*s/G;self.eta=B*S/G
        self.x=self.xi*a*t/(A*T);self.y=d*S/G
        V=x/G;Z=self.xi/A;R=Q+r
        m=Z*a/T
        self.ell=T/H;self.keep=a/H
        self.q=S/G
        self.p=Z*r
        self.z=self.q*R+r*(Z+V)
        self.r=m+((T+a)*(Z+V)+T*self.q)/H
        self.Det=s*S*P/(A*G**2)
        self.S=S*L/G;self.E=E*S/G;self.U=U
        self.W=Q if not J else W[0]*S/G if J==(13,)else W[0]/(G*A*H)
        self.jac=s*S**2*a/(G**3*A**2*T*r*H)
        self.twist=(self.x*self.y*self.Det*U*self.keep*V)**2*self.S*r/self.E**8
        (tw,f),=self.twist.D.items()
        self.D={u:Mat([[i]])for u,i in zip(K.keys,tw)}
        self.angle=lru_cache(None)(self._angle)
        self.moment=lru_cache(None)(self._moment)
        self.A0=m+self.ell*(Z+m)
        self.A1=self.ell*self.q
        self.B0=self.p
        self.B1=R*self.q
        self.AA=V*(T*T+2*a*T+a*a*R)/H**2
        self.BB=r*R*V
        self.AB=r*V*self.ell
    def _angle(self,U,V,c,f,d,edges=()):
        if not c and not f:return self.moment(tuple(sorted(edges+((0,0),)*U+((1,1),)*V)),d)
        if c:
            p=[(self.A0,(0,1),c-1,f),(self.A1,(1,1),c-1,f)]
            if c>1:p.append((self.AA*Q(c-1,2),(1,1),c-2,f))
            if f:p.append((self.AB*Q(f,2),(0,1),c-1,f-1))
        else:
            p=[(self.B0,(0,0),c,f-1),(self.B1,(0,1),c,f-1)]
            if f>1:p.append((self.BB*Q(f-1,2),(0,0),c,f-2))
        return sum((u*self.angle(U,V,i,j,d,tuple(sorted(edges+(pair,))))for u,pair,i,j in p),self.empty)
