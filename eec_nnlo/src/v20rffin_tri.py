"""Triangle with a spectator leaf in a precision simplex at shifted energy degree."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin import *
from v20jfull_triangle import Triangle as Base,Expr,orders
from v20jfull_ratio import ratio,paths0
from v20rffin_data import permute
from v20star import rise


class Triangle(Base):
    def __init__(self,I,J):
        super().__init__(I,J)
        self.T.append(self.one)
        self.evalrow=lru_cache(None)(self._evalrow)

    def _expect(self,d,edges):
        if not edges:return self.one
        i,j=edges[0];rest=edges[1:]
        if i==4:
            assert all(e==(4,4)for e in edges)
            return self.Det**(-len(edges))*rise(Rat([1+d,-2]),len(edges))
        def with_pair(i,j,tail):
            return self.expect(d,tuple(sorted((*tail,tuple(sorted((i,j)))))))
        g=self.T[i]*with_pair(4,j,rest)
        if j!=4:g+=self.C(i,j)*Rat([1,1])*self.expect(d,rest)
        for t,(u,v)in enumerate(rest):
            tail=rest[:t]+rest[t+1:]
            if u!=4:g+=self.C(i,u)*with_pair(j,v,tail)*Q(1,2)
            if v!=4:g+=self.C(i,v)*with_pair(j,u,tail)*Q(1,2)
        return g

    def _radial(self,X,j,k):
        b=Rat([0,1]);m=degree((15,)*self.n,self.J,X)
        M=[X[2]+1+2*b,X[3]+1+2*b,-4-self.n+m-7*b,*([-1]*len(self.J))]
        A={(0,)*len(M):Rat([1])}
        for a in [0]*j+[1]*k:
            T=defaultdict(Rat)
            for i in [a,2,*[3+j for j,r in enumerate(self.J)if r>>(2+a)&1]]:
                for v,c in A.items():
                    h=list(v);h[i]+=1
                    T[tuple(h)]+=c*(M[i]-v[i])
            A=T
        return A

    def _evalrow(self,X,D):
        def terms(m):
            for j in range(m+1):
                for c in range(m-j+1):
                    yield j,c,comb(m,j)*comb(m-j,c)*(-2)**c
        R,_,_,_,H=D
        assert D[1:4]==(-1,-1,-1)and min(R,H)>=0
        d=self.n-R-H
        shift=degree((15,)*self.n,self.J,X)
        fixed=self.x**(X[0]+2)*self.y**(X[1]+2)*self.Det**(-1-d)*self.Jac/(self.v*self.w**2)
        C=defaultdict(Rat)
        for j,c,a in terms(R):
            for k,f,b in terms(H):
                edges=((0,0),)*(R-j-c)+((0,2),)*c+((2,3),)*f
                L=fixed*self.expect(d,edges)
                for (o,p,l,*m),t in self.radial(X,j+k,H-k-f).items():
                    A=X[2]+1-o-c-f
                    B=X[3]+2-p-f
                    assert B>=0,(A,B,X,D)
                    V=L*self.r**A*self.s**B*self.S**(-4-self.n-l+shift)
                    for w,e in zip(self.ext,m):V=V*w**(-1-e)
                    r=gam(d+3)*t*a*b
                    for e,w in V.D.items():C[e]+=w*r
        return {k:Poly(q.coeffs())for k,q in C.items()if q}

    def batch(self,U,cols):
        A=defaultdict(Poly)
        for (X,D),v in pack(U,cols).items():
            for k,p in self.evalrow(X,D).items():A[k]+=p*v
        return clean(self.D,{a:b for a,b in A.items()if b})


def orient0(k,U):
    I,p,J=k
    j,=set(range(4))-set(p)
    a,b=ang[j]
    perm=(a,1-a,b,5-b)
    g=permute(perm)
    J=tuple(sorted(sum(1<<i for i,h in enumerate(perm)if m>>h&1)for m in J))
    return ((I,(1,2,3),J),[(c,j,tuple(x[i]for i in perm),tuple(d[i]for i in g),v)for c,j,x,d,v in U])


def simplex(k,U,cols):
    (I,p,J),T=orient0(k,U)
    f=Triangle(I,J)
    D,E=f.batch(T,cols)
    f.evalrow.cache_clear();f.expect.cache_clear();f.radial.cache_clear()
    K=Set(D);x,t,u,w,v,q=ring().gens()[:6]
    R=q+v*(1+x)*(1+u)*(1+q);F=R*(1+t)+x*(1+u)*(1+q)
    i=K.lookup.get(fkey(R));j=K.lookup.get(fkey(F))
    if i is not None and j is not None:
        d,s=K.product([(x,-1),(1+u,-1),(1+q,-1)])
        m,r=K.product([(1+t,1)])
        Z=defaultdict(Poly)
        for h,Q0 in E.items():
            stack=[(h,Q0)]
            while stack:
                y,H=stack.pop()
                if y[i]>=0 or y[j]>=0:
                    Z[y]+=H
                    continue
                h=list(plus(y,s));h[j]+=1;stack.append((tuple(h),H*d))
                h=list(plus(plus(y,s),r));h[i]+=1;stack.append((tuple(h),-H*m*d))
        return [clean(D,{h:u for h,u in Z.items()if u and (h[i]<0)==flag})for flag in (False,True)
                if any(u and (h[i]<0)==flag for h,u in Z.items())]
    return [(D,E)]


def plan_simplex(k,U,cols):
    units=[]
    for D,E in simplex(k,U,cols):
        V=orders(D)
        if not V:raise ValueError(('simplex order',k,len(E),[str(pp(f))for f in D]))
        units.append((D,E,V[0][-2]))
    return 'simplex',units


if __name__=='__main__':
    run(which=[(0,1,2)],planner=plan_simplex,tag='tri')
