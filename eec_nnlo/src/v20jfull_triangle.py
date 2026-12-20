"""One measured triangle plus a leaf in a precision simplex.

The two measured Schur-complement masses are X and Y, with X+Y=1.
The dimensionless transfers along the triangle are t/(1+t), u/(1+u).
"""
from v20jfull_split import *
from v20cycle import Expr
from v20cycle_probe import paths0
def orient(k,data):
    I,p,J=k
    a,=set(range(4))-set(p)
    z,w=ang[a];perm=(z,1-z,w,5-w)
    mv=[ang.index(tuple(sorted((perm[i],perm[j]))))for i,j in ang]
    L=tuple(sorted(sum(1<<i for i,t in enumerate(perm)if m>>t&1)for m in J))
    U=[(j,tuple(x[i]for i in perm),tuple(d[i]for i in mv),q,idx) for j,x,d,q,idx in data]
    return I,L,U

class Triangle:
    def __init__(self,I,J):
        self.n=len(I);self.J=J
        x,t,u,w,v,q=ring().gens()[:6]
        A=1+x;T=1+t;U=1+u;B=1+q
        H=w*T*U+t*u;S=1+w+v
        R=q+v*A*U*B
        denom=A*T*U*B
        ax=[x*U*B,T,T*R,w*denom+x*t*U*B+T*u*B]
        assert sum(ax)==S*denom
        forms=[sum(ax[i]for i in range(4)if m>>i&1)for m in J]
        fs=[x,t,u,w,v,q,A,T,U,B,H,S,R,*forms]
        K=self.K=Set(set(k for g in fs for k,n in facts(g)))
        def mon(f):
            c,a=K.product([(f,1)])
            return Expr({a:Rat([c])})
        x,t,u,w,v,q,A,T,U,B,H,S,R,*W=map(mon,fs)
        self.ext=[f/(A*T*U*B)for f in W]
        X=x/A;Y=A**-1
        self.one=X**0
        self.X=X;self.Y=Y
        self.x=X/T;self.y=Y/(U*B)
        l=self.l=Y*q/(U*B)
        g=self.g=X*t/T
        h=self.h=Y*u/U
        self.r=R/(A*U*B)
        self.s=w+g+h
        self.w=w;self.v=v
        self.S=S
        self.Jac=A**-2*X*Y**2/(T**2*U**3*B**2)
        self.Det=X*Y*H/(w*T*U)
        self.twist=(self.x*self.y*self.Det)**2*v*w*S**-7
        (tw,c),=self.twist.D.items()
        assert not c-1,c
        self.D={a:Mat([[k]])for a,k in zip(K.keys,tw)}
        self.T=[Y,-X,-X*l,g*Y-h*X]
        self.mu=[self.one,self.one,l,g+h]
        self.var=[Expr({}),Expr({}),v,w]
        self.expect=lru_cache(None)(self._expect)
        self.radial=lru_cache(None)(self._radial)
    def C(self,i,j):
        return self.mu[i]*self.mu[j]+(self.var[i]if i==j else Expr({}))
    def _expect(self,d,edges):
        h=Rat([1,1]);p=Rat([1+d,-2]);B=self.Det**-1
        T=self.T;C=self.C
        if not edges:return self.one
        i,j=edges[0]
        M=C(i,j)*h+T[i]*T[j]*B*p
        if len(edges)==1:return M
        assert len(edges)==2
        k,l=edges[1]
        W=C(i,k)*C(j,l)+C(i,l)*C(j,k)
        U=C(i,k)*T[j]*T[l]+C(i,l)*T[j]*T[k]+C(j,k)*T[i]*T[l]+C(j,l)*T[i]*T[k]
        return M*self.expect(d,edges[1:])+W*(h/2)+U*B*(p/2)+T[i]*T[j]*T[k]*T[l]*B**2*p
    def _radial(self,X,j,k):
        b=Rat([0,1]);M=[X[2]+1+2*b,X[3]+1+2*b,-4-self.n-7*b,*([-1]*len(self.J))]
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
            R,_,_,_,H=D
            assert D[1:4]==(-1,-1,-1)and min(R,H)>=0
            d=self.n-R-H
            G=Rat([0]*n+[z])*Rat(gamma(d+3).coeffs())
            fixed=self.x**(X[0]+2)*self.y**(X[1]+2)*self.Det**(-1-d)
            for j,c,a in terms(R):
                for k,f,b in terms(H):
                    edges=((0,0),)*(R-j-c)+((0,2),)*c+((2,3),)*f
                    L=self.expect(d,edges)
                    for (o,p,l,*m),t in self.radial(X,j+k,H-k-f).items():
                        A=X[2]+1-o-c-f
                        B=X[3]+2-p-f
                        assert A>=-1 and B>=0,(A,B,X,D)
                        V=fixed*L*self.r**A*self.s**B*self.S**(-4-self.n-l)
                        for w,e in zip(self.ext,m):V=V*w**(-1-e)
                        r=G*t*a*b
                        for e,w in V.D.items():C[e]+=w*r
        return (Expr(C)*self.Jac/(self.v*self.w**2)).D
    def get(self,data):
        E={k:Poly(q.coeffs())for k,q in self.expression(data).items()if q}
        return clean(self.D,E)
def orders(D):
    return [z for z in paths0([pp(k)for k in D],m=range(6))if not z[0]and (not z[1]or z[3][-1]==2)]
def pieces(k,c,data=None):
    if data is None:data=cases(c)[k]
    I,J,T=orient(k,data)
    A=Triangle(I,J)
    D,E=A.get(T);K=Set(D)
    if J==(5,):
        x,t,u,w,v,q=ring().gens()[:6]
        R=q+v*(1+x)*(1+u)*(1+q);F=R*(1+t)+x*(1+u)*(1+q)
        i=K.lookup.get(fkey(R));j=K.lookup.get(fkey(F))
        if i is not None and j is not None:
            a,b={},{}
            # F-g*R=x*(1+u)*(1+q), g=1+t.
            d,s=K.product([(x,-1),(1+u,-1),(1+q,-1)])
            m,r=K.product([(1+t,1)])
            Z=defaultdict(Poly)
            for h,Q in E.items():
                stack=[(h,Q)]
                while stack:
                    y,Q=stack.pop()
                    if y[i]>=0 or y[j]>=0:
                        Z[y]+=Q
                        continue
                    h=list(plus(y,s));h[j]+=1;stack.append((tuple(h),Q*d))
                    h=list(plus(plus(y,s),r));h[i]+=1;stack.append((tuple(h),-Q*m*d))
            for h,Q in Z.items():
                if Q:(b if h[i]<0 else a)[h]=Q
            return [clean(D,q)for q in (a,b)if q]
    return [(D,E)]
def solve(k,c,show=False,data=None):
    T=[]
    for D,E in pieces(k,c,data):
        V=orders(D)
        if show:print('part',len(E),V[:1],flush=True)
        T.append(push(D,E,V[0][-2],show,compact=True))
    return total(T)
if __name__=='__main__':
    ctx.cap=15
    for (c,k),data in sorted(tab().items()):
        if c!=1 or len(k[1])!=3 or 4 in k[1]:continue
        print(k,orient(k,data)[1],flush=True)
        for D,E in pieces(k,c,data):
            V=orders(D)
            print('part',len(E),V[:1],flush=True)
