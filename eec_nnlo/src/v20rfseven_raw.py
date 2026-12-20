"""Positive U,F determinant chart including A<=0 and a Q^(-b*xi) tilt."""
from v20rfseven import *
from v20jetsch import DF,deriv,partition,make,powers,initial,ang,ring,prod
from v20rayform import expand,identity,sparse,fkey,exact
from v20jseven_path import change as general_change
from v20jseven_beta import weight,substitution
from itertools import product
b=Rat([0,1])
one=Rat([1])
def change(D,E,repl,jac,variables):
    # All 23 charts have unit numerical content. Send the exponent vector
    # through this integral matrix once. This avoids per-factor mpoly.factor.
    B={};G=[]
    for k in Set(D).keys:
        s=repl(k)
        G.append(s)
        for f,n in s:expand(B,f,identity(1),n*int(D[k][0,0]))
    for f,n in jac:expand(B,f,sparse(1))
    for j in variables:expand(B,ring().gens()[j],sparse(1))
    K=Set(B);c0,x0=K.product(jac)
    assert c0==1
    rows=[K.product(t)for t in G]
    assert all(q==1 for q,l in rows)
    out=defaultdict(Rat)
    A=[[(j,r)for j,r in enumerate(v)if r]for q,v in rows]
    for key,v in E.items():
        if not v:continue
        u=list(x0)
        for k,t in zip(key,A):
            if k:
                for i,j in t:u[i]+=k*j
        out[tuple(u)]+=v
    return {k:exact(w)for k,w in B.items()},{k:v for k,v in out.items()if v}
def mul(a,c):
    return a[0]*c[0],a[1]*c[0]+a[0]*c[1]
def inv(a):
    return one/a[0],-a[1]/a[0]**2
@lru_cache(None)
def ratio(A,k):
    # b(1+2b) Gamma(A-2-2b+b*xi)/Gamma(1-2b+b*xi) * Gamma(1+b*xi)/Gamma(k+b*xi).
    r=b*(1+2*b),Rat([])
    for i in range(1,max(1,A-2)):r=mul(r,(i-2*b,b))
    if A<=2:
        r=(-(1+2*b)/2,-(1+2*b)/4)
        for i in range(A-2,0):r=mul(r,inv((i-2*b,b)))
    for i in range(1,k):r=mul(r,inv((Rat([i]),b)))
    assert r[0].coeffs()[:9]==gam(A).coeffs()[:9]or all(r[0][i]==gam(A)[i]for i in range(10))
    return r
@lru_cache(None)
def tensors(p,D,A,k):
    T=tuple(i for i,m in enumerate(D)for _ in range(m))
    V=defaultdict(lambda:ring().constant(0));I=(7,15)
    for blocks in partition(T):
        for kinds in product((0,1),repeat=len(blocks)):
            m=sum(kinds);n=len(kinds)-m
            H=prod((deriv(I,p,t)[i]for i,t in zip(kinds,blocks)),start=ring().constant(1))
            if H:V[n,m]+=H
    L=[]
    for (n,m),R in V.items():
        r=ratio(A,k)
        for i in range(n):r=mul(r,(A-3-i-3*b,b))
        for i in range(m):r=mul(r,(2-A-i+2*b,-b))
        terms=[(tuple(map(int,e)),z*(-1)**len(T))for e,z in R.terms()]
        L.append((A-3-n,2-A-m,terms,r))
    return L
class Raw:
    def __init__(self,p,K):
        self.p=p;self.K=K
        I=(7,15)
        self.D={g:exact(m)for g,m in initial(I,p,K).items()}
        self.Z=Set(self.D)
        self.U,self.F,W,v=powers(I,p,K)
        self.x=v
        self.axes=[self.Z.lookup.get(g)for g in v]
        self.var=tuple(range(5))+tuple(i+7 for i in p)
        self._base=lru_cache(None)(self.base)
        self._tensor=lru_cache(None)(self.tensor)
    def base(self,J,m,n,l):
        Z=self.Z;S=sum(ring().gens()[:4])
        return Z.product([(self.U,m),(self.F,n),(S,-5+l)]+[(sum(ring().gens()[i]for i in range(4)if j>>i&1),-1)for j in J])
    def tensor(self,p,D,A,k,J,l):
        out=defaultdict(lambda:[Rat([]),Rat([])])
        for m,n,H,r in tensors(p,D,A,k):
            a,g=self._base(J,m,n,l)
            for t,v in H:
                U=list(g)
                for i,h in enumerate(t):
                    if h:U[self.axes[i]]+=h
                w=out[tuple(U)]
                w[0]+=r[0]*a*v;w[1]+=r[1]*a*v
        return [(k,v)for k,v in out.items()if any(v)]
    def expression(self,X,dual=False):
        T=defaultdict(Rat);W=defaultdict(Rat)
        for (I,J,e,D,r),y in X.items():
            if r>1 or (r and not dual):continue
            assert r>=0
            A=len(I)-sum(D)
            u=list(e)+[0]*8
            q=1
            for i,(l,h)in enumerate(ang):
                v=D[i]
                u[l]-=v;u[h]-=v
                if v<0:u[7+i]=-1-v;q*=factorial(-1-v)
            for i in (0,1):u[i]+=4-A
            g=[0]*self.Z.n
            for i,t in enumerate(u):
                if t:g[self.axes[i]]+=t
            y=y/q
            for z,(f,d) in self._tensor(self.p,D,A,len(I)-1,J,degree(I,J,e)):
                h=plus(z,g)
                if not r:T[h]+=y*f
                if dual:W[h]+=y*(b*f if r else d)
        return [{k:v for k,v in d.items()if v}for d in ((T,W)if dual else (T,))]

    def collapse4(self,E):
        assert self.p==(4,)
        x,y,r,s,u=ring().gens()[:5];w=ring().gens()[11]
        B=(1+u)*r+s;P=(1+u)*(x+y)+B;W=P+w*B
        assert self.U==(x+y)*W and self.F==P*W
        D=self.D;Z=self.Z
        iq=Z.lookup[fkey(w)];iw=Z.lookup[fkey(W)]
        H={f:identity(1)*int(M[0,0])for f,M in D.items()}
        del H[Z.keys[iq]],H[Z.keys[iw]]
        expand(H,P,identity(1),-1)
        expand(H,B,sparse(1))
        G=Set(H)
        active={i:G.lookup[f]for i,f in enumerate(Z.keys)if i not in(iq,iw)}
        out=defaultdict(Rat)
        factors={}
        for v,g in E.items():
            a=v[iq];n=v[iw]
            z=[0]*G.n
            for i,j in active.items():z[j]=v[i]
            if (n,a)not in factors:factors[n,a]=G.product([(P,n+a+1),(B,-1-a)])
            f,z0=factors[n,a]
            out[plus(z,z0)]+=g*weight(n,a)*f
        H={k:exact(t)for k,t in H.items()}
        return H,{k:v for k,v in out.items()if v}
    def plus4(self,X):
        E=self.expression(X,True)
        v=tuple(range(5))
        H,Y=self.collapse4(E[0]);_,Y1=self.collapse4(E[1])
        D,U=substitution(H,Y,v);_,U1=substitution(H,Y1,v)
        return D,U,U1,v
if __name__=='__main__':
    for name in sys.argv[1:]:
        n=manifest()['groups'][name]
        X=Raw(tuple(n['p']),tuple(n['K']))
        _,A=data(name,1,True)
        for c,w in A.items():
            if X.p==(4,):
                D,E,F,v=X.plus4(w)
            else:
                D=X.D;v=X.var
                E,F=X.expression(w,True)
            V=paths(D,v)
            ord0=V[0][1]if V else tuple(i for i in v if i!=0)
            print(name,c,len(E),len(F),V[:1],check(D,E,ord0),flush=True)
            break

