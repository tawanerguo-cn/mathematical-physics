"""Factor the angular sources after the (a,t,h,d,v,z) map.
This avoids expanding products of original Schwinger determinants."""
from v20rfseven_pair import *
from itertools import product
from functools import lru_cache
from collections import defaultdict,Counter
from math import factorial

def fold_key(k,vectors,m):
    out=[0]*m
    for i,e in enumerate(k):
        if e:
            for j,t in vectors[i]:out[j]+=e*t
    return tuple(out)

class Plan:
    def __init__(self,R):
        self.R=R
        M,jac,L,var=setup(R)
        self.var=var
        self.D,_=change(R.D,{},M.__getitem__,jac,var)
        self.tilt={}
        for a,c in L:expand(self.tilt,a,identity(1),c)
        self.tilt={k:int(exact(w)[0,0])for k,w in self.tilt.items()}
        self.Z=Z=Set(self.D)
        def unit(q):
            n,k=Z.product(q)
            assert n==1
            return tuple((i,t)for i,t in enumerate(k)if t)
        self.rows=[unit(M[v])for v in R.Z.keys]
        self.jac=Z.product(jac)[1]
        self.ori=[self.rows[i]if i is not None else ()for i in R.axes]
        self.f=[pp(k)for k in Z.keys]
        self.active=[i for i,k in enumerate(Z.keys)if len(k)>1]
        self.g=[Z.lookup.get(fkey(a))for a in ring().gens()]
        self.jet={}
        if R.p==(2,4):
            from v20rfseven_laurent import jet
            self.jet=jet(self)
        self.op=lru_cache(None)(self.source)
        self.form=lru_cache(None)(self.tensor)
        self.base=lru_cache(None)(self.factor)
        self.fixed=lru_cache(None)(self.fixed)
    def push(self,k):
        return fold_key(k,self.rows,self.Z.n)
    def factor(self,J,m,n,d):
        u,g=self.R._base(J,m,n,d)
        assert u==1
        return plus(self.push(g),self.jac)
    def source(self,q,t):
        P=deriv((7,15),self.R.p,t)[q]
        if not P:return {}
        # Evaluate the numerator in true chart variables, divide known common
        # factors exactly and keep other monomials separate.
        X=[]
        for g,c in P.terms():
            u=fold_key(tuple(map(int,g)),self.ori,self.Z.n)
            X.append((u,int(c)))
        low=list(map(min,zip(*(g for g,c in X))))
        Y=ring().constant(0)
        for h,z in X:
            T=ring().constant(z)
            for k,e in enumerate(h):
                if e>low[k]:T*=self.f[k]**(e-low[k])
            Y+=T
        for k in self.active:
            while True:
                W,err=divmod(Y,self.f[k])
                if err:break
                Y=W;low[k]+=1
        out={}
        for h,z in Y.terms():
            w=low.copy()
            for i,l in enumerate(h):
                if l:w[self.g[i]]+=int(l)
            out[tuple(w)]=int(z)
        if len(out)>len(X):
            direct=Counter()
            for h,z in X:direct[h]+=z
            out=dict(direct)
        if t in self.jet:
            candidate=self.jet[t][q]
            # Prove the identity as a polynomial, clearing a common Laurent
            # denominator before using the shorter expression.
            if len(candidate)<=len(out):
                merged=list(out.items())+[(g,-z)for g,z in candidate.items()]
                lo=tuple(map(min,zip(*(g for g,c in merged))))
                E=ring().constant(0)
                for g,z in merged:
                    f=ring().constant(z)
                    for j,(p,h)in enumerate(zip(g,lo)):
                        if p>h:f*=self.f[j]**(p-h)
                    E+=f
                assert not E,(q,t)
                out=candidate
        return out
    def tensor(self,D):
        T=tuple(i for i,m in enumerate(D)for _ in range(m))
        Z=self.Z
        W=defaultdict(Counter)
        def mult(A,B):
            Y=Counter()
            for g,v in A.items():
                for h,u in B.items():Y[plus(g,h)]+=v*u
            return Y
        for cuts in partition(T):
            for ix in product((0,1),repeat=len(cuts)):
                X={Z.one[1]:(-1)**len(T)}
                for q,t in zip(ix,cuts):
                    X=mult(X,self.op(q,tuple(t)))
                    if not X:break
                if X:W[len(ix)-sum(ix),sum(ix)].update(X)
        return W
    def fixed(self,I,J,D,l):
        A=len(I)-sum(D);Z=self.Z
        out=defaultdict(lambda:[Rat([]),Rat([])])
        for (n,m),H in self.form(D).items():
            r=ratio(A,len(I)-1)
            for i in range(n):r=mul_dual(r,(A-3-i-3*b,b))
            for i in range(m):r=mul_dual(r,(2-A-i+2*b,-b))
            f=self.base(J,A-3-n,2-A-m,l)
            for p,z in H.items():
                if not z:continue
                q=out[plus(f,p)]
                q[0]+=r[0]*z;q[1]+=r[1]*z
        return [(k,r)for k,r in out.items()if any(r)]
    def expression(self,X):
        T=defaultdict(Rat);W=defaultdict(Rat)
        for (I,J,e,D,r),y in X.items():
            if r>1 or not y:continue
            A=len(I)-sum(D)
            u=list(e)+[0]*8
            q=1
            for i,(l,h)in enumerate(ang):
                v=D[i]
                u[l]-=v;u[h]-=v
                if v<0:u[7+i]=-1-v;q*=factorial(-1-v)
            for i in (0,1):u[i]+=4-A
            g=fold_key(u,self.ori,self.Z.n)
            y=y/q
            for z,(f,d) in self.fixed(I,J,D,degree(I,J,e)):
                h=plus(z,g)
                if not r:T[h]+=y*f
                W[h]+=y*(b*f if r else d)
        return self.D,{k:v for k,v in T.items()if v},{k:v for k,v in W.items()if v},self.tilt,self.var
from v20rfseven_raw import mul as mul_dual

def compare(base,alt,show=False):
    D,E,G,s,var=base
    F,X,Y,t,u=alt
    assert D==F and s==t and var==u
    def mapped(A,x):
        def at(f):
            r=0
            for v,c in f:
                w=int(c)
                for j,e in enumerate(v):
                    if e:w*=x[j]**e
                r+=w
            return Q(r)
        vals=[at(f)for f in Set(D).keys]
        @lru_cache(None)
        def pw(k,e):return vals[k]**e
        Z=Rat([])
        for p,w in A.items():
            V=Q(1)
            for i,e in enumerate(p):
                if e:V*=pw(i,e)
            Z+=w*V
        return Z
    for seed in (1,3):
        x=[i+seed for i in range(12)]
        for A,B in ((E,X),(G,Y)):
            delta=mapped(A,x)-mapped(B,x)
            assert all(not delta[j]for j in range(8))
    if show:print('agree',len(E),len(X),len(G),len(Y),flush=True)
if __name__=='__main__':
    from v20rfseven_guard import install
    install()
    from v20rfseven_batch import info,get
    branch,name,c=sys.argv[1],sys.argv[2],int(sys.argv[3])
    X=get(branch,name)[1][c];m=info(branch)['groups'][name]
    R=Raw(tuple(m['p']),tuple(m['K']))
    plan=Plan(R);st=time.monotonic()
    A=plan.expression(X)
    print('compact',len(X),len(A[1]),len(A[2]),round(time.monotonic()-st,1),flush=True)
    for k,w in sorted({(q,t):len(plan.op(q,t))for q in (0,1)for d in set(u[3]for u in X)for p in partition(tuple(i for i,z in enumerate(d)for _ in range(z)))for t in p}.items()):print(k,w)
    if '--check'in sys.argv:compare(reduce_pair(R,X),A,True)
