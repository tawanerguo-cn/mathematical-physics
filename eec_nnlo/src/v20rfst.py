"""Block-diagonal energy gauge for a mixed three-plus-four mass cycle."""
from v20rfringnat import *
from v20cycle import Expr
from v20jetsch import gamma
from math import comb
class STrunk(Square):
    active=(2,6,7,4,0,3,8)
    derivative=TCycle.derivative
    def __init__(self,I,J,m):
        assert not J or set(J)=={13}
        super().__init__(I,J,None,False,m)
        x,y,r,s,u,v,t,a,d=ring().gens()[:9]
        X=1+x;B=1+d
        new=Set(list(self.K.keys)+[fkey(f)for f in (u,1+u,(1+s)*X*B+u*d)])
        ids=[new.lookup[k]for k in self.K.keys]
        def rekey(f):
            if isinstance(f,list):return list(map(rekey,f))
            if not isinstance(f,Expr):return f
            z={}
            for k,p in f.D.items():
                h=[0]*new.n
                for l,t0 in zip(ids,k):h[l]=t0
                z[tuple(h)]=p
            return Expr(z)
        for n0,v0 in list(self.__dict__.items()):setattr(self,n0,rekey(v0))
        self.K=new
        def mon(f):
            c,t=new.product([(f,1)])
            return Expr({t:Rat([c])})
        self.U=mon(1+u)
        self.E=mon((1+s)*X*B+u*d)/(mon(X)*mon(B))
        self.twist=self.twist*self.S**8*self.U**2/self.E**8
        (tw,f),=self.twist.D.items()
        assert not f-1
        self.D={k:Mat([[i]])for k,i in zip(new.keys,tw)}
        self.W=self.W[0]if J else self.one
        self.deriv=lru_cache(None)(self.derivative)
        self.rr=lru_cache(None)(lambda n:self.r**n)
        self.zz=lru_cache(None)(lambda n:self.z**n)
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
            Y0=self.x**(X[0]+2)*self.y**(X[1]+2)*self.Det**(-1-d)*self.U**(3-self.n+X[1])
            for j,c,a in terms(R):
                for k,f,b in terms(H):
                    L=self.angle(H-k-f,R-j-c,c,f,d)
                    for (o,p,h,l,m),w in self.deriv(X,j,k).items():
                        A=X[2]+2-o-c;B=X[3]+2-p-f
                        assert min(A,B)>=0
                        Y=Y0*self.H**(p-X[3]-2)*self.S**(1-self.n-h)
                        Y=Y*self.E**(-5-l)*self.W**(-len(self.J)-m)
                        V=Y*self.rr(A)*self.zz(B)*L
                        t=G*w*a*b
                        for v,q in V.D.items():C[v]+=q*t
        return (Expr(C)*self.jac).D
def prepare(idx,c,show=False):
    I,J,sec,W=next(chosen(idx,c))
    C=defaultdict(Poly)
    st=monotonic()
    for m,U in W.items():
        S=STrunk(I,J,m)
        for (X,D),p in reduce_rows(U).items():
            if not p:continue
            V=S.expression([(0,X,D,Q(1),0)])
            for k,v in V.items():
                if v:C[k]+=(p*Poly(v.coeffs())).truncate(9)
        if show:print('prepared',idx,c,m,len(U),len(C),round(monotonic()-st,2),flush=True)
    return S,S.D,{k:v for k,v in C.items()if v}
