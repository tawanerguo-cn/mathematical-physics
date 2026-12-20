"""Forest of integer Gaussian poles off the detector edge."""
from v20rayform import *
from v20raychoose import firsts,next_all
from flint import fmpq_series as Rat,ctx
from math import factorial,prod
def topo(P):
    avail={0,1};Q=list(P);walk=[]
    if P==(4,):avail.add(2)
    while Q:
        for j in Q:
            i,k=ang[j]
            if (i in avail)^(k in avail):break
        else:raise ValueError('not a forest',P)
        if k in avail:i,k=k,i
        walk.append((j,k,i))
        Q.remove(j);avail.add(k)
    return walk
def sectors(P):
    return (0,1)if len(P)==2 and 4 in P else (0,)

class Geometry:
    def __init__(self,I,p,J,sector=0):
        self.I,self.p,self.J=I,p,J
        self.n=len(I)
        self.sector=sector
        self.walk=W=topo(p)
        self.S=ring();g=self.g=self.S.gens()
        z0=self.S.constant(0)
        self.vars=tuple(range(4))+tuple(7+i for i in p)
        if set(I)-{15}:
            self.mask,=set(I)-{15}
            self.ext,=[i for i in range(4)if not self.mask>>i&1]
            self.vars+=(4,)
        else:self.mask=None
        self.u=g[4]if self.mask else z0
        x=self.x=list(g[:4]);w=self.w=list(x)
        L=self.L=[z0]*4
        for j,k,i in W:
            L[k]=g[7+j]
            x[k]=w[k]+L[k]
        if len(W)==2 and W[1][2]==W[0][1]:
            (_,a,_),(_,c,_)=W
            if sector:
                L[c]+=L[a]
                w[a]+=L[c]-L[a]
                x[a]=g[a];x[c]=w[c]+L[c]
            else:L[a]+=L[c]
        else:assert not sector
        z=self.z=list(x)
        for j,k,i in W:z[i]+=L[k]
        for j,k,i in W:assert z[k]==L[k]+w[k]
        Z=self.Z=z[0]+z[1]
        self.total=sum(x)
        self.alpha=1+self.u
        def ext(m):
            H=sum(x[i]for i in range(4)if m>>i&1)
            if self.mask and m>>self.ext&1:H+=self.u*x[self.ext]
            return H
        self.norm=ext(15)
        self.add=[ext(m)for m in J]
        self.active={k for j,k,i in W}
        self.root={2,3}-self.active
        B=[(self.total,1),(self.norm,-8),(self.alpha,2),(Z,-3)]
        for i in (0,1):B.extend([(x[i],2),(z[i],2)])
        for i in self.active:B.extend([(x[i],2),(z[i],-2),(w[i],1)])
        for i in self.root:B.extend([(x[i],2),(z[i],-1)])
        self.twist=B
        H={}
        for a,e in B:expand(H,a,identity(1),e)
        for P in [*x,*z,*w,*self.add,*[g[k]for k in self.vars],*[L[k]for k in self.active]]:
            expand(H,P,sparse(1))
        self.D={k:exact(v)for k,v in H.items()}
        self.K=Set(self.D)
        self.axis=[self.K.lookup.get(fkey(t))for t in self.g]
        self.bare=lru_cache(None)(self._bare)
        self.angavg=lru_cache(None)(self._angular)
    def _bare(self,X,D,d):
        x,z,L,w=self.x,self.z,self.L,self.w
        B=[(self.total,1-self.n),(self.norm,-5),(self.Z,d)]
        B.extend((p,-1)for p in self.add)
        if self.mask:
            B.extend([(self.alpha,4+X[self.ext]-self.n-(self.mask&3).bit_count()),
                      (self.u,self.I.count(self.mask)-1)])
        for i in [0,1]:B.extend([(x[i],X[i]+2),(z[i],-1-d)])
        for j,i,a in self.walk:
            k=-D[j];assert 1<=k<=2
            B.extend([(x[i],X[i]+1),(z[i],k-1),(L[i],k-1),(w[i],-k)])
        for i in self.root:B.extend([(x[i],X[i]+1),(z[i],-1)])
        return self.K.product(B)
    def forms(self):
        if hasattr(self,'noise'):return
        x,z,L,w=self.x,self.z,self.L,self.w
        class P:
            def __init__(t,f=(),a=1,v=None):
                if v is not None:t.v={k:z for k,z in v.items()if z}
                elif not a:t.v={}
                else:
                    c,k=self.K.product(f)
                    t.v={k:Rat([a*c])}
            def __add__(t,q):
                if not isinstance(q,P):return t+P(a=q)
                out=dict(t.v)
                for k,z in q.v.items():out[k]=out.get(k,0)+z
                return P(v=out)
            __radd__=__add__
            def __mul__(t,q):
                if not isinstance(q,P):return P(v={k:a*q for k,a in t.v.items()})
                out=defaultdict(Rat)
                for k,a in t.v.items():
                    for l,b in q.v.items():out[plus(k,l)]+=a*b
                return P(v=out)
            __rmul__=__mul__
            def __sub__(t,q):return t+q*(-1)
        self.P=P;self.o=P(a=0)
        C=[{0:P(),1:P([(z[1],1),(self.Z,-1)])},
           {0:P(),1:P([(z[0],1),(self.Z,-1)],-1)},{},{}]
        var=[P([(self.Z,-1)]),P([(self.Z,1),(z[0],-1),(z[1],-1)]),None,None]
        for i in self.root:
            C[i]={i:P()}
            var[i]=P([(z[i],-1)])
        for j,i,r in self.walk:
            M=P([(L[i],1),(z[i],-1)])
            C[i]={a:M*f for a,f in C[r].items()}
            C[i][i]=P()
            var[i]=P([(w[i],1),(z[i],-2)])
        f=[[C[i].get(k,self.o)-C[j].get(k,self.o)for k in range(4)]for i,j in ang]
        self.noise=f,var
    def _angular(self,D,d):
        self.forms()
        L=[j for j,k in enumerate(D)for _ in range(k)]
        h=Rat([1,1]);tilt=Rat([1+d,-2])
        P=self.P
        f,V=self.noise
        @lru_cache(None)
        def dot(i,j,k):
            return sum((f[i][a]*f[j][a]*V[a]for a in ([1]if k else [0,2,3])),start=self.o)
        R=self.o
        for perm in permutations(range(len(L))):
            rem=set(perm);cyc=0
            while rem:
                i=next(iter(rem));cyc+=1
                while i in rem:rem.remove(i);i=perm[i]
            for bit in product((0,1),repeat=len(L)):
                a=h**cyc
                for j in range(sum(bit)):a*= (tilt+j)/(h+j)
                B=P()
                for i,j in enumerate(perm):B=B*dot(L[i],L[j],bit[i])
                R=R+B*a
        return R.v
    def expression(self,col=4,data=None):
        # b*(1+2b) Gamma(A-2h)/Gamma(1-2b).
        from v20jetsch import gamma
        if data is None:data=cases(col)[self.I,self.p,self.J]
        T=defaultdict(Rat)
        for j,x,d,v,idx in data:
            a=self.n-sum(d);e=a-3
            c,h=self.bare(x,d,e)
            p=Rat([0]*j+[c*v])*Rat(gamma(a).coeffs())
            for k,y in self.angavg(d,e).items():T[plus(h,k)]+=p*y
        return {k:p for k,p in T.items()if p}
    def lean(self,T):
        # Monomial factors and true poles. Expand polynomial numerators
        # only when no occurrence of that form appears in a denominator.
        drop=set()
        for j,f in enumerate(self.K.keys):
            if len(f)==1 or any(i<0 for l,i in f)or self.D[f].rank():continue
            if all(t[j]>=0 for t in T):drop.add(j)
        Y=defaultdict(Rat)
        for v,w in T.items():
            h=list(v);P=self.S.constant(1)
            for k in drop:
                if h[k]:
                    P*=pp(self.K.keys[k])**h[k]
                    h[k]=0
            for m,c in P.terms():
                q=h[:]
                for i,n in enumerate(m):
                    if n:q[self.axis[i]]+=int(n)
                Y[tuple(i for j,i in enumerate(q)if j not in drop)]+=w*c
        D={k:self.D[k]for j,k in enumerate(self.K.keys)if j not in drop}
        return D,{k:v for k,v in Y.items()if v}
    def paths(self,D,force_u=False):
        K=frozenset(k for k in D if len(k)>1)
        return firsts(K,tuple(sorted(self.vars)),force_u)
